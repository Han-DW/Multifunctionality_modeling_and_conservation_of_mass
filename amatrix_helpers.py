"""Helpers for Imbalance_attr_cons.ipynb.

Turn the A matrices written by ecospold2matrix (``ecospold_to_Leontief``: A, F, PRO, STR) into
dataset-level supply and use tables, match datasets with their unallocated parent activity, and
pair cut-off and consequential datasets. Imported by the notebook (``from amatrix_helpers import *``).
"""

# =============================================================================
# Each A column is ONE dataset (activity UUID + reference product). It is turned
# into a one-dataset "SUT column" with the same keys as before ('U', 'V', 'G_act',
# 'activities', 'products', 'STR'), so the rest of the notebook keeps working:
#
#   column id  = '<activity UUID>@<product UUID>'      (SEP = '@')
#   V[p, c]    = reference amount of the dataset (signed, as in the .spold file)
#   U[:, c]    = inputs of the dataset, rows summed by product (as in the SUT U)
#   G_act[:,c] = elementary exchanges of the dataset
#
# The normalization of A (per unit, or per |unit| with positive_waste=True) is
# undone with the reference amount taken from the merged SUT of the same system
# model (V[p, activity] of a merged column = amount of dataset (activity, p)).
# Summing the dataset columns of one activity must then give back the merged SUT
# column: check_against_sut() verifies exactly that.
#
# '@' is used because '_' and '#' already mark heterogeneous splits in this
# notebook ('<id>_<suffix>'), and base_id() / suffix() below keep that working.
# =============================================================================
import gzip
import pickle
import warnings

import numpy as np
import pandas
import scipy.sparse as sp

SEP = '@'


# ----------------------------------------------------------------- id helpers
def base_id(x):
    """Id without the heterogeneous-split suffix ('<id>_<sfx>' or '<id>#<sfx>')."""
    return str(x).replace('#', '_').split('_')[0]


def suffix(x):
    """Heterogeneous-split suffix (including its leading '_' or '#'), '' if none.
    Replaces the hard-coded x[36:], which only works for 36-character UUIDs."""
    return str(x)[len(base_id(x)):]


def act_of(c):
    """Activity UUID of a dataset column (works with or without split suffix)."""
    return base_id(c).split(SEP)[0]


def prod_of(c):
    """Reference product UUID of a dataset column, None for activity-level ids."""
    b = base_id(c)
    return b.split(SEP)[1] if SEP in b else None


def is_dataset_id(c):
    return SEP in str(c)


# ----------------------------------------------------------------- matrix helpers
def to_sp(df):
    """scipy CSC matrix of a (sparse or dense) DataFrame."""
    try:
        return df.sparse.to_coo().tocsc()
    except AttributeError:
        return sp.csc_matrix(df.to_numpy(dtype=float))


def sparse_df(M, index, columns):
    return pandas.DataFrame.sparse.from_spmatrix(sp.csc_matrix(M), index=index, columns=columns)


def load_pickle(path):
    if isinstance(path, dict):
        return path
    with gzip.open(path, 'rb') as f:
        return pickle.load(f)


# ----------------------------------------------------------------- A -> dataset tables
def leontief_to_tables(symm, sut=None, dense_G=True):
    """Turn an ecospold_to_Leontief pickle into dataset-level SUT-like tables.

    symm : path to '<project>Pandas_symmNorm.gz.pickle' (or the loaded dict)
    sut  : path to the merged SUT pickle of the SAME system model (or the dict).
           Needed for the reference amounts (scale and sign). Without it, every
           dataset is kept per unit of reference product (amount = +/-1).
    dense_G : return G_act dense, like the SUT pickles (the natural-resource cell and
           the column assignments in the notebook need a dense G_act). U and V stay sparse.
    """
    d = load_pickle(symm)
    A, F, PRO, STR = d['A'], d['F'], d['PRO'], d['STR']
    pdata = d.get('processingdata') or {}
    pw = str(pdata.get('wasteflows_are_positive', 'False')) == 'True'
    if str(pdata.get('flows_forced_positive', 'False')) == 'True':
        warnings.warn('A was built with force_all_positive=True: the original signs '
                      'cannot be recovered. Rebuild A with force_all_positive=False.')
    if PRO.index.duplicated().any():
        raise ValueError('Duplicated process labels in PRO: check the ecospold2matrix log '
                         'for duplicate outflows before using this A matrix.')

    A = A.reindex(index=PRO.index, columns=PRO.index)
    F = F.reindex(columns=PRO.index)
    act = PRO['activityId'].astype(str).to_numpy()
    prod = PRO['productId'].astype(str).to_numpy()
    cols = pandas.Index([a + SEP + p for a, p in zip(act, prod)])
    n = len(PRO)

    # ---- reference amount of each dataset
    is_treat = PRO['productName'].astype(str).str.startswith('[treatment for] ').to_numpy()
    sign_guess = np.where(pw & is_treat, -1.0, 1.0)
    amount = sign_guess.copy()
    source = np.full(n, 'unit (no SUT)', dtype=object)
    if sut is not None:
        s = load_pickle(sut)
        Vs = to_sp(s['V']).tocsr()
        pidx = pandas.Series(np.arange(len(s['V'].index)), index=s['V'].index)
        aidx = pandas.Series(np.arange(len(s['V'].columns)), index=s['V'].columns)
        ri = pidx.reindex(prod).to_numpy()
        ci = aidx.reindex(act).to_numpy()
        ok = ~(np.isnan(ri) | np.isnan(ci))
        vals = np.zeros(n)
        vals[ok] = np.asarray(Vs[ri[ok].astype(int), ci[ok].astype(int)]).ravel()
        found = vals != 0
        amount[found] = vals[found]
        source[found] = 'SUT V'
        source[~found] = 'unit (not in SUT V)'
        if pw:
            bad = found & (np.sign(vals) != sign_guess)
            if bad.any():
                warnings.warn(f'{int(bad.sum())} datasets: sign of the SUT reference amount '
                              'differs from the "[treatment for]" label; the SUT sign is used.')
        products = s['products']
    else:
        warnings.warn('No SUT given: datasets are kept per unit of reference product.')
        products = (PRO.drop_duplicates('productId').set_index('productId')
                    .reindex(columns=['productName', 'unitName']))
    if not pw and (source != 'SUT V').any():
        warnings.warn(f'{int((source != "SUT V").sum())} datasets without SUT amount and '
                      'positive_waste=False: their sign is assumed positive.')

    # ---- undo the normalization (and the waste-row sign flip of positive_waste=True)
    Asp = to_sp(A).tocsr()
    Fsp = to_sp(F).tocsc()
    if pw:
        Uraw = sp.diags(np.sign(amount)) @ Asp @ sp.diags(np.abs(amount))
        Fraw = Fsp @ sp.diags(np.abs(amount))
        dummy = PRO['activityName'].astype(str).str.contains('Recycled Content cut-off').to_numpy()
        if dummy.any() and Asp[np.where(dummy)[0], :].nnz:
            if sut is None:
                warnings.warn(f'{int(dummy.sum())} "Recycled Content cut-off" rows were forced '
                              'positive (abs) by positive_waste=True; their original sign is '
                              'lost. Give the SUT, or rebuild A with positive_waste=False.')
            else:
                # positive_waste=True forced these rows positive (abs). In the raw data
                # they are mostly NEGATIVE inputs: the producer sends its recyclable by-product to the
                # cut-off. The sign is taken back from the merged SUT (raw signs): U[product, activity].
                Su = to_sp(s['U']).tocsr()
                upos = pandas.Series(np.arange(len(s['U'].index)), index=s['U'].index)
                M = Uraw.tocoo()
                sel = dummy[M.row]
                pr = upos.reindex(prod[M.row[sel]]).to_numpy()
                ac = aidx.reindex(act[M.col[sel]]).to_numpy()
                ok2 = ~(np.isnan(pr) | np.isnan(ac))
                sgn = np.ones(int(sel.sum()))
                vals = np.zeros(int(sel.sum()))
                vals[ok2] = np.asarray(Su[pr[ok2].astype(int), ac[ok2].astype(int)]).ravel()
                sgn[vals < 0] = -1.0
                data = M.data.copy()
                data[sel] = np.abs(data[sel]) * sgn
                Uraw = sp.coo_matrix((data, (M.row, M.col)), shape=M.shape).tocsr()
                print(f'{int(dummy.sum())} "Recycled Content cut-off" rows forced positive by positive_waste=True: '
                      f'sign restored from the SUT for {int(sel.sum())} entries ({int((sgn < 0).sum())} negative).')
    else:
        Uraw = Asp @ sp.diags(amount)
        Fraw = Fsp @ sp.diags(amount)

    # ---- rows by product (like the untraceable SUT U), products in SUT order
    prods = pandas.Index(products.index)
    extra = pandas.Index(pandas.unique(pandas.Index(prod))).difference(prods)
    prods = prods.append(extra)
    pos = pandas.Series(np.arange(len(prods)), index=prods)
    S = sp.csr_matrix((np.ones(n), (pos[prod].to_numpy(), np.arange(n))), shape=(len(prods), n))
    U = S @ Uraw
    V = sp.csc_matrix((amount, (pos[prod].to_numpy(), np.arange(n))), shape=(len(prods), n))

    keep = [k for k in ('activityId', 'productId', 'activityName', 'productName', 'unitName',
                        'activityType', 'geography', 'ISIC', 'productionVolume') if k in PRO.columns]
    activities = PRO[keep].copy()
    activities.index = cols
    activities['reference_amount'] = amount
    activities['amount_source'] = source
    if 'activityType' in activities:
        activities['activityType'] = pandas.to_numeric(activities['activityType'],
                                                       errors='coerce').fillna(0).astype(int)

    if len(extra):
        products = products.reindex(prods)
        names = PRO.drop_duplicates('productId').set_index('productId')
        for k in ('productName', 'unitName'):
            if k in products and k in names:
                products.loc[extra, k] = names.loc[extra, k]

    return {'U': sparse_df(U, prods, cols),
            'V': sparse_df(V, prods, cols),
            'G_act': (pandas.DataFrame(Fraw.toarray(), index=F.index, columns=cols) if dense_G
                      else sparse_df(Fraw, F.index, cols)),
            'activities': activities,
            'products': products,
            'STR': STR,
            'PRO': PRO,
            'processingdata': pdata}


# ----------------------------------------------------------------- validation
def check_against_sut(tables, sut, rtol=1e-6, top=10):
    """Sum the dataset columns of each activity and compare with the merged SUT.
    Returns a DataFrame with one row per activity (relative error of U, V, G_act)."""
    s = load_pickle(sut)
    cols = tables['V'].columns
    acts = pandas.Index(pandas.unique(pandas.Index([act_of(c) for c in cols])))
    apos = pandas.Series(np.arange(len(acts)), index=acts)
    W = sp.csr_matrix((np.ones(len(cols)), (np.arange(len(cols)), apos[[act_of(c) for c in cols]].to_numpy())),
                      shape=(len(cols), len(acts)))
    out = {}
    for k in ('U', 'V', 'G_act'):
        rows = tables[k].index.union(s[k].index)
        mine = to_sp(tables[k].reindex(index=rows).fillna(0)) @ W
        theirs = to_sp(s[k].reindex(index=rows, columns=acts).fillna(0))
        diff = sp.linalg.norm((mine - theirs).tocsc(), axis=0)
        ref = sp.linalg.norm(theirs.tocsc(), axis=0)
        out[f'{k}_abs_err'] = diff
        out[f'{k}_rel_err'] = diff / np.where(ref == 0, 1, ref)
    res = pandas.DataFrame(out, index=acts)
    res['activityName'] = tables['activities'].drop_duplicates('activityId').set_index('activityId').reindex(acts)['activityName'].values
    bad = res[[c for c in res if c.endswith('rel_err')]].max(axis=1) > rtol
    print(f'{len(acts)} activities checked, {int(bad.sum())} differ by more than rtol={rtol:g}')
    for k in ('U', 'V', 'G_act'):
        print(f'  {k:5s}: {int((res[k + "_rel_err"] > rtol).sum())} activities differ')
    if bad.any():
        print(res[bad].sort_values('U_rel_err', ascending=False).head(top))
    return res


# ----------------------------------------------------------------- matching helpers
def ds_to_unal(tables, matching, split=True):
    """{dataset column: unallocated UUID}, through the activity UUID of the column.
    split=True : split columns get the parent's UUID + their suffix (as in the heterogeneous splitting).
    split=False: only unsplit columns (reproduces the old rename(columns=unal_to_X))."""
    m = matching['UUID_unal']
    out = {}
    for c in tables['V'].columns if isinstance(tables, dict) else tables:
        a, sfx = act_of(c), suffix(c)
        if (sfx and not split) or a not in m.index:
            continue
        u = m.loc[a]
        if isinstance(u, pandas.Series):
            u = u.iloc[0]
        if u == 0 or pandas.isna(u):
            continue
        out[c] = u + sfx
    return out


def invert_many(d):
    """{value: [keys]}: inverse of a many-to-one dict (several datasets per activity)."""
    inv = {}
    for k, v in d.items():
        inv.setdefault(v, []).append(k)
    return inv


def matching_by_dataset(tables, matching):
    """Matching table re-indexed by dataset column (one row per dataset)."""
    cols = [c for c in (tables['V'].columns if isinstance(tables, dict) else tables)
            if act_of(c) in matching.index]
    m = matching.loc[[act_of(c) for c in cols]].copy()
    m.index = pandas.Index(cols, name=matching.index.name)
    return m


def datasets_of(tables, activity_uuid):
    """All dataset columns of one activity UUID."""
    cols = tables['V'].columns if isinstance(tables, dict) else tables
    return [c for c in cols if act_of(c) == activity_uuid]


def expand_cols(df, mapping, cols):
    """Columns `cols` taken from df[mapping[c]] (one parent column can feed several
    datasets). Replaces df.rename(columns=unal_to_X).loc[:, cols], which fails when
    several datasets share one parent. Columns without a parent are left out."""
    cols = [c for c in cols if mapping.get(c) in df.columns]
    out = df.reindex(columns=[mapping[c] for c in cols])
    out.columns = pandas.Index(cols)
    return out


def pair_datasets(map_a, map_b, fallback_parents=None):
    """1:1 pairs between two models. Returns {dataset in a: dataset in b}.
    1. same unallocated parent (incl. split suffix) AND same reference product;
    2. fallback: for parents in `fallback_parents` (single-functional parents, compared without split
       suffix) that have exactly ONE dataset in each model, those two datasets, even when the reference
       products differ (e.g. the consequential model makes a consumed by-product the reference)."""
    key_b = {}
    for c, u in map_b.items():
        key_b.setdefault((u, prod_of(c)), []).append(c)
    pairs = {}
    for c, u in map_a.items():
        hit = key_b.get((u, prod_of(c)), [])
        if len(hit) == 1:
            pairs[c] = hit[0]
    if fallback_parents:
        allowed = set(fallback_parents)
        by_a, by_b = {}, {}
        for c, u in map_a.items():
            by_a.setdefault(u, []).append(c)
        for c, u in map_b.items():
            by_b.setdefault(u, []).append(c)
        used_b = set(pairs.values())
        for u, cs in by_a.items():
            ks = by_b.get(u, [])
            if (base_id(u) in allowed and len(cs) == 1 and len(ks) == 1
                    and cs[0] not in pairs and ks[0] not in used_b):
                pairs[cs[0]] = ks[0]
    return pairs


def negative_resources(tables):
    """Natural-resource rows of G_act made negative, sparse-safe (sparse-safe version of the
    natural-resource cell in the notebook)."""
    G = tables['G_act']
    rows = np.where(G.index.isin(tables['STR'].index[tables['STR']['comp'] == 'natural resource']))[0]
    try:
        M = G.sparse.to_coo().tocoo()
    except AttributeError:
        G.iloc[rows, :] = -np.abs(G.iloc[rows, :])
        return G
    m = np.isin(M.row, rows)
    data = M.data.copy()
    data[m] = -np.abs(data[m])
    return sparse_df(sp.coo_matrix((data, (M.row, M.col)), shape=M.shape), G.index, G.columns)


# combinations of kinds merged into another combination, ONLY for pairs with the same imbalance
# in both models (|relative imbalance difference| <= ZERO_TOL, as in the pie chart). Applied in the figure cells.
# (cut-off kind, consequential kind) -> (model whose kind changes, new kind)
#   unconventional_allocation -> substitution: one co-product multiplied and the other one set to 0 instead of
#       dividing all other flows -> allocation -> substitution
#   singlefunc -> singular_correction: consequential dataset identical to the parent -> singlefunc -> singlefunc
KIND_MERGES = {('unconventional_allocation', 'substitution'): ('cutoff', 'allocation'),
               ('singlefunc', 'singular_correction'): ('conseq', 'singlefunc')}
ZERO_TOL = 1e-6          # [%] |relative difference| at or below this = same imbalance


def merge_zero_difference(plot_data, zero_tol=None, merges=None, verbose=True):
    """Return plot_data with KIND_MERGES applied to the rows with |relative_difference| <= zero_tol [%].
    The kinds of the classification stay in 'cutoff_kind_classified' / 'conseq_kind_classified'; 'transition'
    is rebuilt. Rows with an imbalance difference keep their kinds."""
    zero_tol = ZERO_TOL if zero_tol is None else zero_tol
    merges = KIND_MERGES if merges is None else merges
    pdat = plot_data.copy()
    for col in ('cutoff_kind', 'conseq_kind'):
        if col + '_classified' not in pdat:
            pdat[col + '_classified'] = pdat[col]
        pdat[col] = pdat[col + '_classified']
    zero = pdat['relative_difference'].abs() <= zero_tol
    for (kc, kk), (model, kind) in merges.items():
        hit = (pdat['cutoff_kind_classified'] == kc) & (pdat['conseq_kind_classified'] == kk)
        pdat.loc[hit & zero, 'cutoff_kind' if model == 'cutoff' else 'conseq_kind'] = kind
        if verbose:
            print(f'{kc} -> {kk}: {int((hit & zero).sum())} with the same imbalance merged ({model} kind -> {kind}), '
                  f'{int((hit & ~zero).sum())} with an imbalance difference kept')
    pdat['transition'] = pdat['cutoff_kind'].astype(str) + ' → ' + pdat['conseq_kind'].astype(str)
    return pdat
