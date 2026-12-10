"""Paths used by Imbalance_attr_cons.ipynb. Edit this file (or set the environment variables) before running.

Every path is relative to this folder unless you give an absolute one. Every input file is outside the
repository except the files of data/mass_balance/: ecoinvent is licensed, and Mass_balanced_EOL_v2.gz.pickle contains
ecoinvent data (see README.md).
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _path(env, default):
    p = Path(os.environ.get(env, default))
    return p if p.is_absolute() else ROOT / p


# ---------------------------------------------------------------- ecoinvent 3.10 (licensed, needed for Part 1)
# Matrices written by ecospold2matrix from the ecoSpold2 files of each system model:
#   *_LeontiefPandas_symmNorm.gz.pickle  ecospold_to_Leontief (A, F, PRO, STR; one column per dataset)
#   *Pandas_SUT.gz.pickle                ecospold_to_sut (supply and use tables; one column per activity)
EI_DIR = _path('ECOINVENT_DIR', 'data/ecoinvent/3.10')
CUTOFF_A = EI_DIR / 'cutoff' / 'ei3.10_cutoff_LeontiefPandas_symmNorm.gz.pickle'
CUTOFF_SUT = EI_DIR / 'cutoff' / 'ei3.10_cutoffPandas_SUT.gz.pickle'
CONSEQ_A = EI_DIR / 'consequential' / 'ei3.10_consequential_LeontiefPandas_symmNorm.gz.pickle'
CONSEQ_SUT = EI_DIR / 'consequential' / 'ei3.10_consequentialPandas_SUT.gz.pickle'
UNAL_SUT = EI_DIR / 'ei3.10Pandas_SUT.gz.pickle'                     # unallocated ("undefined") database
EI_OVERVIEW = EI_DIR / 'Database-Overview-for-ecoinvent-v3.10.xlsx'  # sheets 'Undefined AO', 'Cut-Off AO', 'Consequential AO'

# ---------------------------------------------------------------- mass balancing (needed for Parts 2 and 3)
# Mass-balanced unallocated tables from earlier work. Not public: the file contains ecoinvent data.
MB_PICKLE = _path('MB_PICKLE', 'data/private/Mass_balanced_EOL_v2.gz.pickle')   # VmU, G_act, mu, mu_f

# Published with this repository
MB_DIR = _path('MASS_BALANCE_DIR', 'data/mass_balance')
_RUN = '1000000' + '18' + '_water_nl'                     # run label of the element-composition results
LAY_CSV = MB_DIR / f'lay_unscaled{_RUN}.csv'              # element composition of products (elements x products)
LAY_F_CSV = MB_DIR / f'lay_f_unscaled{_RUN}.csv'          # element composition of elementary flows
COEF_CSV = MB_DIR / f'coef_unscaled{_RUN}.csv'            # water and carbon added per unallocated activity
CAPITAL_CSV = MB_DIR / 'Mass_3_10_validated.csv'          # column 0: product UUID, column 2: 1 = capital good
DATA_310 = MB_DIR / 'data_310.gz.pickle'                  # product and flow masses (f_mu_init, f_mu_f_init) for table_fixer
TABLE_FIXER_DIR = ROOT                                    # table_fixer.py is in this folder

# ---------------------------------------------------------------- written by the notebook
# The intermediate files stay in this folder by default: the notebook that draws the examples of the
# supplementary PDF reads inspect_state.gz.pickle and kind_combinations.csv from its working directory.
WORK_DIR = _path('WORK_DIR', '.')
INSPECT_STATE = WORK_DIR / 'inspect_state.gz.pickle'
KINDS_CUTOFF_CSV = WORK_DIR / 'final_kinds_cutoff_graph.csv'
KINDS_CONSEQ_CSV = WORK_DIR / 'final_kinds_conseq_graph.csv'
TABLES_PICKLE = WORK_DIR / 'tables_3.pickle'
KIND_COMBINATIONS_CSV = WORK_DIR / 'kind_combinations.csv'
FIG_DIR = _path('FIG_DIR', 'results')                     # figures (PDF) and supplementary tables (CSV)
FIG_DIR.mkdir(parents=True, exist_ok=True)

PART1_INPUTS = [CUTOFF_A, CUTOFF_SUT, CONSEQ_A, CONSEQ_SUT, UNAL_SUT, EI_OVERVIEW]
PART2_INPUTS = [MB_PICKLE, LAY_CSV, LAY_F_CSV, COEF_CSV, CAPITAL_CSV, DATA_310, TABLE_FIXER_DIR / 'table_fixer.py']


def check_inputs(paths):
    """Raise a FileNotFoundError that lists every missing input file."""
    missing = [str(p) for p in paths if not Path(p).exists()]
    if missing:
        raise FileNotFoundError('Missing input files (set the paths in config.py):\n  ' + '\n  '.join(missing))
    print(f'all {len(paths)} input files found')
