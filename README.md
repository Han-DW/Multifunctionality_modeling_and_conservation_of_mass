# Multifunctionality modelling and conservation of mass in ecoinvent 3.10

Code and supplementary examples for the article *The effect of multifunctionality modeling in contributional and
consequential databases on conservation of mass*.

Every dataset of the ecoinvent 3.10 cut-off and consequential system models is compared, exchange by exchange, with
the activity of the unallocated ("undefined") database it comes from (its *parent*). The comparison assigns a *kind* to
each dataset (allocation, substitution, corrections, ...), and the element imbalances of paired cut-off and consequential
datasets are compared.

## Contents

| File | What it is |
|---|---|
| `Imbalance_attr_cons.ipynb` | The analysis, with the outputs of the authors' run |
| `amatrix_helpers.py` | Functions used by the notebook: dataset-level tables from the A matrices, matching with the unallocated parent, pairing of cut-off and consequential datasets |
| `config.py` | Paths to the input files and to the output folder |
| `table_fixer.py` | Adds obvious missing flows (oxygen, tailings, compressed air, unit errors, concrete waste) as in the mass-balanced unallocated database |
| `data/mass_balance/` | Element composition of products (`lay_*`) and elementary flows (`lay_f_*`), water and carbon added per activity (`coef_*`), product and flow masses (`data_310.gz.pickle`), capital-good flags (`Mass_3_10_validated.csv`) |
| `Kind_combination_examples_supplementary.pdf` | Supplementary information: counts of datasets per kind and per combination of kinds, the rules used to assign the kinds, and one worked example per combination |
| `requirements.txt` | Python packages |

The notebook has three parts:

1. **Kinds** – classifies every cut-off and consequential dataset against its unallocated parent.
2. **Imbalances** – computes the element imbalance of every dataset (unallocated, cut-off, consequential).
3. **Results** – pairs cut-off and consequential datasets of the same parent and reference product, compares their
   relative imbalances, and writes the figures and supplementary tables to `results/`.

## Data

ecoinvent is licensed, so the repository holds only the files derived from the mass-balancing work that contain no
ecoinvent exchanges.

| Needed for | Files | Where |
|---|---|---|
| Part 1 | ecoinvent 3.10 cut-off, consequential and unallocated databases, as pickles written by [ecospold2matrix](https://github.com/majeau-bettez/ecospold2matrix): `ecospold_to_Leontief` for the cut-off and consequential models (`*_LeontiefPandas_symmNorm.gz.pickle`), supply and use tables for the three models (`*Pandas_SUT.gz.pickle`) | ecoinvent licence; put them in `data/ecoinvent/3.10/` |
| Part 1 | `Database-Overview-for-ecoinvent-v3.10.xlsx` | ecoinvent website (licensees); `data/ecoinvent/3.10/` |
| Parts 2 and 3 | element compositions, water and carbon added, masses, capital-good flags, `table_fixer.py` | this repository |
| Parts 2 and 3 | `Mass_balanced_EOL_v2.gz.pickle` (mass-balanced unallocated tables) | not public: it contains ecoinvent data <!-- TODO: reference to the mass-balancing article --> |

Readers with an ecoinvent licence can run **Part 1** and reproduce the kinds of all datasets, the counts of the
supplementary PDF and the inspection tables. Parts 2 and 3 stop at their input check without
`Mass_balanced_EOL_v2.gz.pickle`.

## Running

```bash
pip install -r requirements.txt
```

1. Put the ecoinvent files in `data/ecoinvent/3.10/` (and `Mass_balanced_EOL_v2.gz.pickle` in `data/private/` if you
   have it), or edit `config.py`, or set the environment variables `ECOINVENT_DIR` and `MB_PICKLE`. Both folders are
   in `.gitignore`.
2. Open `Imbalance_attr_cons.ipynb` and run Parts 1 and 2 in order.
3. Restart the kernel at the start of Part 3 (Part 2 uses a lot of memory) and run Part 3.

The notebook writes `inspect_state.gz.pickle`, `final_kinds_*_graph.csv`, `tables_3.pickle` and
`kind_combinations.csv` to this folder (change `WORK_DIR` in `config.py` to move them), and figures and supplementary
tables to `results/`.

The authors ran the notebook with Python 3.11.
python 3.11.5
numpy==1.24.4
pandas==2.0.3
scipy==1.11.1
openpyxl==3.0.10
scikit-learn==1.3.0
matplotlib==3.7.2
plotly==5.9.0
ipython==8.15.0
jupyter==1.0.0

## Licence

MIT License

Copyright (c) 2026 Han De Wachter

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

ecoinvent data remain subject to the ecoinvent licence.
