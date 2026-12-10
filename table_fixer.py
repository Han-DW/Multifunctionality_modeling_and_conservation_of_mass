""" Function to add obvious missing flows to ecoinvent

License: BSD

Author:
    Han De Wachter
"""

import gzip
import pickle
import pandas
import numpy as np
import copy


def fix_flows(sut, mu, mu_f, imb):
    """
    Function that adds missing oxygen flows, tailing inputs, fixes unit errors and waste flows of concrete use.
    Parameters
    ----------
    sut : dictionary
        Ecoinvent in supply and use table form.
    mu : pandas DataFrame
        Mass of every product in ecoinvent.
    mu_f : pandas Dataframe
        Mass of every elementary flow in ecoinvent.
    imb : pandas Dataframe
        Imbalance of every activity in the ecoinvent database.
    Returns
    -------
    sut : dictionary
        Ecoinvent in supply and use table form with fixed flows
    """
    if not sut:
        raise ValueError('sut is empty: give the supply and use tables to fix')
    # All manipulations
    sut_end = copy.deepcopy(sut)
    f_mu_het = mu
    f_mu_f_het = mu_f
    an_imb_het = imb
    sut_end['products'] = sut_end['products'].loc[sut_end['U'].index, :]
    sut_end['activities'] = sut_end['activities'].loc[sut_end['U'].columns, :]
    for prod in sut_end['U'].index[sut_end['U'].index.str.contains('EOL')]:
        f_mu_het.loc[prod,:] = f_mu_het.loc[prod.split('EOL')[0],:]
    f_mu_het = f_mu_het.loc[sut_end['U'].index, :]

    def used_by(prod):
        res = list(
            set(sut_end['U'].loc[prod, :].where(sut_end['U'].loc[prod, :].gt(0)).dropna(axis=1, how='all').columns) |
            set(sut_end['V'].loc[prod, :].where(sut_end['V'].loc[prod, :].lt(0)).dropna(axis=1, how='all').columns))
        return res

    def produced_by(prod):
        res = list(
            set(sut_end['U'].loc[prod, :].where(sut_end['U'].loc[prod, :].lt(0)).dropna(axis=1, how='all').columns) |
            set(sut_end['V'].loc[prod, :].where(sut_end['V'].loc[prod, :].gt(0)).dropna(axis=1, how='all').columns))
        return res

    def el_produce(el):
        res = list(
            set(sut_end['G_act'].loc[el, :].where(sut_end['G_act'].loc[el, :].gt(0)).dropna(axis=1, how='all').columns))
        return res

    def el_use(el):
        res = list(
            set(sut_end['G_act'].loc[el, :].where(sut_end['G_act'].loc[el, :].lt(0)).dropna(axis=1, how='all').columns))
        return res

    def prod_identifier(name):
        boo = sut_end['products'].loc[:, 'productName'].str.contains(name)
        res = sut_end['products'].loc[boo, 'productName']
        return res

    def ef_identifier(name):
        boo = sut_end['STR'].loc[:, 'name'].str.contains(name)
        res = sut_end['STR'].loc[boo, 'name']
        return res

    # Fix oxygen input when burning diesel
    sut_end['V'].loc['O2input', :] = None
    sut_end['U'].loc['O2input', :] = None
    sut_end['products'].loc['O2input', :] = None
    sut_end['products'].at['O2input', 'productName'] = 'O2input'
    sut_end['products'].at['O2input', 'unitName'] = 'kg'
    diesel = sut_end['products'].loc[
        sut_end['products'].loc[:, 'productName'].str.startswith('diesel'), 'productName'].index
    carbon = [l for l in ef_identifier('Carbon dioxide').index.values]
    for act in used_by(diesel):
        if (act in el_produce(carbon)):
            # imbalance between 0.5 and 1*carbon emissions -> O2 in U = imbalance
            if act in an_imb_het.T.index:
                agg = act
            elif an_imb_het.T.index.str.contains(act).any():
                agg = an_imb_het.T.loc[an_imb_het.T.index.str.contains(act), :].index[0]
            else:
                continue
            if (0.5 * sut_end['G_act'].loc[carbon, act].sum() < an_imb_het.T.loc[agg, '0']) and (
                    an_imb_het.T.loc[agg, '0'] < 1 * sut_end['G_act'].loc[carbon, act].sum()):
                sut_end['U'].loc['O2input', act] = an_imb_het.T.loc[agg, '0']
                # 32/44*sut_end['G_act'].loc[carbon, act].sum()
            # an_imb_het is the flow that is missing, not the imbalance variable
    print('Diesel done')

    sut_end['U'] = sut_end['U'].fillna(0)
    sut_end['V'] = sut_end['V'].fillna(0)
    f_mu_end = copy.deepcopy(f_mu_het)
    f_mu_end.loc['O2input', '0'] = 1

    # Fix compressed air released into the air
    sut_end['V'].loc['airoutput', :] = None
    sut_end['U'].loc['airoutput', :] = None
    sut_end['products'].loc['airoutput', :] = None
    sut_end['products'].at['airoutput', 'productName'] = 'airoutput'
    sut_end['products'].at['airoutput', 'unitName'] = 'kg'
    VmUend = sut_end['V'].fillna(0) - sut_end['U'].fillna(0)
    compressed = sut_end['products'].loc[
        sut_end['products'].loc[:, 'productName'].str.contains('compressed air'), 'productName'].index
    sut_end['V'].loc['airoutput',:] = sut_end['U'].loc[compressed, :].mul(f_mu_end.loc[compressed, '0'], axis=0).sum()

    # Fix land use change carbon dioxide to soil -> add that it comes from the air
    carbfromair = sut_end['STR'].loc[sut_end['STR'].loc[:,'name'] == 'Carbon dioxide, in air'].index
    carbtosoil = sut_end['STR'].loc[sut_end['STR'].loc[:,'name'] == 'Carbon dioxide, to soil or biomass stock'].index
    unequal = ~((sut_end['G_act'].loc[carbtosoil,:]).sum()==-(sut_end['G_act'].loc[carbfromair,:]).sum())
    to_fix = sut_end['activities'].loc[unequal.index][unequal].loc[:, 'activityName'].str.contains('land ')
    to_fix = sut_end['activities'].loc[to_fix.index][to_fix].index
    sut_end['G_act'].loc[carbfromair, to_fix] = -sut_end['G_act'].loc[carbtosoil, to_fix].sum().values


    # Fix oxygen input when agricultural activity
    activities_to_filter = [
        "cabbage white production", "cucumber production", "lettuce360 production", "celery675 production",
        "radish production", "kiwi production", "melon production", "green asparagus production",
        "papaya production", "pineapple production", "fennel production", "avocado production",
        "paris market carrot production", "spinach production", "cabbage red production", "zucchini production",
        "broccoli production", "grape production", "lettuce361 production", "iceberg lettuce production",
        "cauliflower production", "chili production", "aubergine production", "aubergine production, open field",
        "aubergine production, in heated greenhouse", "coriander production", "sesame seed production",
        "millet production", "tomato production, fresh grade", "kenaf production, irrigated",
        "flax production", "sunn hemp production", "fibre production, cotton, ginning",
        "fibre production, jute, retting", "textile production, jute, weaving", "cashew production",
        "castor bean production", "chickpea production", "pomegranate production", "mango production",
        "jute production, irrigated", "bell pepper production, in heated greenhouse",
        "bell pepper production, open field", "rice production, basmati", "rice production, non-basmati",
        "maize starch production", "potato starch production", "mustard production"
    ]
    agricultural_activities = sut['activities'].loc[
        sut['activities']['activityName'].isin(activities_to_filter)].index.values.tolist()
    agricultural_activities += sut['activities'].loc[sut['activities']['activityName'].str.contains(
        r'\bsilage\b|\bseed\b|\bbeet\b|\bgrass\b|\borganic\b|\bsugar production\b|\bsugarcane\b|\bgrain\b|\bplanting\b|\bfeed production\b|\bbean\b|\bcrop\b|\bSwiss integrated production\b',
        case=False, na=False)].index.values.tolist()

    for act in el_use(carbon):
        if (act in agricultural_activities) and (an_imb_het.T.loc[act, '0'] < 0):
            if (0.5 * sut_end['G_act'].loc[carbon, act].sum() > an_imb_het.T.loc[act, '0']) and (
                    an_imb_het.T.loc[act, '0'] > 1 * sut_end['G_act'].loc[carbon, act].sum()):
                sut_end['V'].loc['O2input', act] = -an_imb_het.T.loc[act, '0']
    print('Agri done')

    # Fix tailing input for sulfidic tailings
    sul_tail = [l for l in prod_identifier('sulfidic tailings').index.values]
    sut_end['V'].loc['tailing_input', :] = None
    sut_end['U'].loc['tailing_input', :] = None
    sut_end['products'].loc['tailing_input', :] = None
    sut_end['products'].at['tailing_input', 'productName'] = 'tailing_input'
    sut_end['products'].at['tailing_input', 'unitName'] = 'kg'
    for act in produced_by(sul_tail):
        if act in an_imb_het.T.index:
            agg = act
        elif an_imb_het.T.index.str.contains(act).any():
            agg = an_imb_het.T.loc[an_imb_het.T.index.str.contains(act), :].index[0]
        else:
            continue
        if (0.75 * sut_end['V'].loc[sul_tail, act].sum() < an_imb_het.T.loc[agg, '0']) and (
                an_imb_het.T.loc[agg, '0'] < 1.25 * sut_end['V'].loc[sul_tail, act].sum()):
            sut_end['U'].loc['tailing_input', act] = an_imb_het.T.loc[agg, '0']
        #elif (sut_end['U'].loc[sul_tail,act].sum()) < 0 and (-0.75 * sut_end['U'].loc[sul_tail, act].sum() <
        #     an_imb_het.T.loc[agg, '0']) and (
        #     an_imb_het.T.loc[agg, '0'] < -1.25 * sut_end['U'].loc[sul_tail, act].sum()):
        #    sut_end['U'].loc['tailing_input', act] = an_imb_het.T.loc[agg, '0']
    f_mu_end.loc['tailing_input', '0'] = 1
    print('Tailing done')

    # Fix unit errors
    from difflib import SequenceMatcher
    # Function to check if two product names are similar
    def are_similar(name1, name2, threshold=0.3):
        return SequenceMatcher(None, name1, name2).ratio() > threshold

    # Extract product names
    product_names = sut_end['products']['productName']
    product_units = sut_end['products']['unitName']

    # Initialize a set to collect activities to filter out
    activities_to_filter = set()

    # Iterate over each activity
    for activity in VmUend.columns:
        interacting_products = VmUend.index[VmUend[activity] != 0]
        product_names_for_activity = product_names.loc[interacting_products]
        interaction_values = VmUend[activity].loc[interacting_products]
        product_units_for_activity = product_units.loc[interacting_products]
        # Compare product names within each activity's interacting products
        for i, (name1, value1, unit1) in enumerate(
                zip(product_names_for_activity, interaction_values, product_units_for_activity)):
            if activity in activities_to_filter:
                break
            for name2, value2, unit2 in zip(product_names_for_activity[i + 1:], interaction_values[i + 1:],
                                            product_units_for_activity[i + 1:]):
                if (value1 == -value2) and (abs(value1) != 1) and (unit1 != unit2) and are_similar(name1,
                                                                                                   name2):  # Check conditions
                    activities_to_filter.add(activity)
                    if sut_end['U'].loc[sut_end['products']['productName'] == name1, activity][0] == -value1:
                        sut_end['U'].loc[sut_end['products']['productName'] == name1, activity] = value2 * f_mu_end.loc[
                            sut_end['products']['productName'] == name1, '0']
                    elif sut_end['V'].loc[sut_end['products']['productName'] == name1, activity][0] == value1:
                        sut_end['V'].loc[sut_end['products']['productName'] == name1, activity] = -value2 * \
                            f_mu_end.loc[sut_end['products']['productName'] == name1, '0']
                    # kg output (value 1) veranderen naar value 2 * f_mu_het(name2)
                    # Activities that interact with flow with the wrong unit
                    break
    print('Unit done')
    # Filter out these activities from the DataFrame
    filtered_sut = VmUend.loc[:, list(activities_to_filter)]

    # Fix concrete densities; waste streams
    conc = [l for l in prod_identifier('concrete').index.values]
    # conc m3 coming in and kg going out with 'waste' in name ->
    # amount in kg should be around m3*density
    conc_in = sut_end['products'].loc[conc, :].loc[sut_end['products'].loc[conc, 'unitName'] == 'm3', :].index
    conc_in = [l for l in conc_in if l in VmUend.index]
    conc_out = set(
        sut_end['products'].loc[conc, :].loc[sut_end['products'].loc[conc, 'unitName'] == 'kg', :].index) & set(
        sut_end['products'].loc[conc, :].loc[sut_end['products'].loc[conc, 'productName'].str.contains('waste'),
        :].index)
    conc_out = [l for l in conc_out if l in VmUend.index]
    if sut_end['products']['productName'].str.contains('inert waste, for final disposal').sum() > 0:
        conc_out.append(sut_end['products'].loc[
                        sut_end['products']['productName'].str.contains('inert waste, for final disposal')].index[0])
    for activity in [act for act in set(used_by(conc_in)) & set(produced_by(list(conc_out)))]:
        if activity in produced_by(prod_identifier('waste reinforced concrete').index):
            if not sut_end['products'].loc[sut_end['products']['productName'].str.contains('reinforcing steel')].index[
                       0] in conc_in:
                conc_in.append(
                    sut_end['products'].loc[sut_end['products']['productName'].str.contains('reinforcing steel')].index[
                        0])
        elif sut_end['products'].loc[sut_end['products']['productName'].str.contains('reinforcing steel')].index[
            0] in conc_in:
            conc_in.remove(
                sut_end['products'].loc[sut_end['products']['productName'].str.contains('reinforcing steel')].index[0])
        conc_imb = VmUend.loc[conc_in, activity].mul(f_mu_end.loc[conc_in, '0'], axis=0).sum() - VmUend.loc[
            conc_out, activity].mul(f_mu_end.loc[conc_out, '0'], axis=0).sum()
        if activity in an_imb_het.T.index:
            agg = activity
        elif an_imb_het.T.index.str.contains(activity).any():
            agg = an_imb_het.T.loc[an_imb_het.T.index.str.contains(activity), :].index[0]
        else:
            continue
        if (0.1 * abs(conc_imb) < abs(an_imb_het.T.loc[agg, '0'])):
            # and (abs(an_imb_het.T.loc[activity,'0'])<1.25*abs(conc_imb)):
            # 0.1 gives the biggest reduction of imbalance
            # Actually used concrete inputs
            conc_in_used = VmUend.loc[conc_in, activity].where(VmUend.loc[conc_in, activity] != 0).dropna().index
            # Compute the value to be assigned (amount coming in)
            # massa in-uit buiten concrete van producerende/coefficient in producerende*coefficient in gebruikende
            value_to_assign = VmUend.loc[~VmUend.index.isin(conc_in_used), produced_by(conc_in_used)].mul(
                f_mu_end.loc[:, '0'], axis=0).sum().div(VmUend.loc[conc_in_used, produced_by(conc_in_used)]).mul(
                VmUend.loc[conc_in_used, activity], axis=0).T.drop_duplicates()
            value_to_assign.replace(np.inf, np.nan, inplace=True)
            # Assign the value
            # out = in*out_fraction
            sut_end['V'].loc[conc_out, activity] = value_to_assign.sum().sum() * VmUend.loc[conc_out, activity] / \
                                                   VmUend.loc[conc_out, activity].sum()
    print('Conc done')

    # fix mass imbalance in production = mass use*prod coeff/use coeff and use not imbalanced -> unit capital and missing flow
    unit_prods = list(sut_end['products'].loc[sut_end['products'].loc[:, 'unitName'] == 'unit', :].index)
    for elem in unit_prods:
        if elem not in VmUend.index:
            unit_prods.remove(elem)
    for elem in unit_prods:
        if elem not in VmUend.index:
            unit_prods.remove(elem)

    an_imb_end = pandas.DataFrame(index=an_imb_het.index, columns=an_imb_het.columns)  # Without .T for matrix
    an_imb_end.loc['0', :] = VmUend.mul(f_mu_end.loc[:, '0'], axis=0).sum() + sut_end['G_act'].mul(
        f_mu_f_het.loc[:, '0'], axis=0).sum()

    for acti in VmUend.loc[unit_prods, :].where(VmUend.loc[unit_prods, :].lt(0)).dropna(how='all', axis=1).columns:
        # for using activities
        if acti in an_imb_het.T.index:
            agg = acti
        elif not an_imb_het.T.loc[an_imb_het.T.index.str.contains(acti), :].index.empty:
            agg = an_imb_het.T.loc[an_imb_het.T.index.str.contains(acti), :].index[0]
        else:
            continue
        if np.isclose(an_imb_end.loc['0', agg], 0, rtol=0, atol=1e-3):
            # use not imbalanced # absolute(a - b) <= (atol + rtol * absolute(b))
            for prod in VmUend.loc[unit_prods, acti].loc[VmUend.loc[unit_prods, acti] != 0].dropna().index:  # for use
                if VmUend.loc[prod, :].where(VmUend.loc[prod, :].gt(0)).dropna(how='all').index.isin(an_imb_end.columns).all():
                    prodimb = an_imb_end.loc['0', VmUend.loc[prod, :].where(VmUend.loc[prod, :].gt(0)).dropna(
                        how='all').index]  # mass imbalance in production
                else:
                    prodimb = pandas.Series(0, index=VmUend.loc[prod, :].where(VmUend.loc[prod, :].gt(0)).dropna(how='all').index)
                use = VmUend.loc[unit_prods, acti].mul(f_mu_end.loc[unit_prods, '0'], axis=0) / VmUend.loc[
                    prod, acti]  # mass use/use coeff
                if len(use.where(use != 0).dropna()) == len(prodimb.where(prodimb != 0).astype('float64').dropna().drop_duplicates()):
                    if np.isclose(use.where(use != 0).dropna(),
                              prodimb.where(prodimb != 0).astype('float64').dropna().drop_duplicates(), rtol=0.1,
                              atol=0).all():
                        # absolute(a - b) <= (atol + rtol * absolute(b))
                        print(prod, sut_end['products'].loc[prod, 'productName'])
    # if mass imbalance in production = mass use*prod coeff/use coeff and use not imbalanced -> unit capital and missing flow
    print('Cap done')

    sut_end['U'] = sut_end['U'].fillna(0)
    sut_end['V'] = sut_end['V'].fillna(0)
    VmUend = sut_end['V'] - sut_end['U']

    an_imb_end.loc['0', :] = VmUend.mul(f_mu_end.loc[:, '0'], axis=0).sum() + sut_end['G_act'].mul(
        f_mu_f_het.loc[:, '0'], axis=0).sum()
    return sut_end
