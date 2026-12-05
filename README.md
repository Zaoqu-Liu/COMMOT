> **OmniSpatial fork (branch `omnispatial`).** This is a fork of [zcang/COMMOT](https://github.com/zcang/COMMOT) (MIT, licence and
> authorship unchanged), made at upstream commit `d117445`, used by OmniSpatial to run COMMOT. What this fork changes and why:
>
> * `pyproject.toml`: the build requirements were `setuptools ~= 59.8` and `cython ~= 0.29.24`. The package is pure Python (no
>   extension is compiled, there is no `setup.py`), so Cython is dropped and setuptools is `>= 61`. With the old pins a build in an
>   isolated environment fails on current Python versions, and `pip install --no-build-isolation` was needed.
> * `commot/tools/_downstream_analysis.py`: `import karateclub` moved from the top of the module into the one branch that needs it
>   (`group_cell_communication(dissimilarity_method='graphwave')`). Before, `import commot` failed whenever `karateclub` was missing, and
>   its dependency chain does not install on current Python versions. `setup.cfg`: `karateclub` moved from the required packages to
>   the extra `graphwave`.
> * `commot/tools/_spatial_communication.py`, `CellCommunication.__init__` (two lines): `df_ligrec.iloc[i][0]` is `df_ligrec.iloc[i, 0]`. The old form
>   reads a Series by integer label, which pandas 3 no longer falls back to a position for; it made
>   `cluster_communication_spatial_permutation` (which builds its table with string column names) fail under pandas 3. Same values as before.
> * Version `0.0.3.post1`, so that this build can be told apart from PyPI `0.0.3`.
> * Nothing else: the algorithm, the optimal-transport code and the results are unchanged. On the same inputs the numbers are those of
>   upstream (checked on Python 3.13, numpy 2.5, scipy 1.18, POT 0.9.7; the largest difference to the results of 0.0.3 on Python 3.11 was
>   below 2e-14 over 12 ligand-receptor pairs).
> * The `main` branch of this fork holds an earlier, separate set of changes (an optimised rewrite, 2025-12) and is not part of this branch.
>
> Upstream README follows unchanged.

# COMMOT
Screening cell-cell communication in spatial transcriptomics via collective optimal transport 

[![PyPI](https://img.shields.io/pypi/v/commot?logo=PyPI)](https://pypi.org/project/commot)
![pytest](https://github.com/zcang/COMMOT/actions/workflows/python-package.yml/badge.svg)
[![Read the Docs](https://readthedocs.org/projects/commot/badge/?version=latest)](https://commot.readthedocs.io/en/latest/)


## Installation
Install from PyPI by `pip install commot` or install from source by cd to this directory and `pip install .`

[Optional] Install [tradeSeq](https://github.com/statOmics/tradeSeq) in R to analyze the CCC differentially expressed genes. \
Currently, tradeSeq version 1.0.1 with R version 3.6.3 has been tested to work. \
In order for the R-python interface to work properly, rpy2==3.4.2 and anndata2ri==1.0.6 should be installed.
To use this feature, install from PyPI by `pip install commot[tradeSeq]` or from source by `pip install .[tradeSeq]`.

## Usage
**Basic usage**

_Import packages_
```
import commot as ct
import scanpy as sc
import pandas as pd
import numpy as np
```
_Load a spatial dataset_ \
(e.g., a Visium dataset)
```
adata = sc.datasets.visium_sge(sample_id='V1_Mouse_Brain_Sagittal_Posterior')
adata.var_names_make_unique()
```
_Basic processing_
```
sc.pp.normalize_total(adata, inplace=True)
sc.pp.log1p(adata)
```
_Specify ligand-receptor pairs_
```
LR=np.array([['Tgfb1', 'Tgfbr1_Tgfbr2', 'Tgfb_pathway'],['Tgfb2', 'Tgfbr1_Tgfbr2', 'Tgfb_pathway'],['Tgfb3', 'Tgfbr1_Tgfbr2', 'Tgfb_pathway']],dtype=str)
df_ligrec = pd.DataFrame(data=LR)
```
(or use pairs from a ligand-receptor database `df_ligrec=ct.pp.ligand_receptor_database(database='CellChat', species='mouse')`.)

_Construct CCC networks_ \
Use collective optimal transport to construct CCC networks for the ligand-receptor pairs with a spatial distance constraint of 200 (coupling between cells with distance greater than 200 is prohibited). For example, the spot-by-spot matrix for the pair Tgfb1 (ligand) and Tgfbr1_Tgfbr2 (receptor)is stored in `adata.obsp['commot-user_database-Tgfb1-Tgfbr1_Tgfbr2']`. The total sent or received signal for each pair is stored in `adata.obsm['commot-user_database-sum-sender']` and `adata.obsm['commot-user_database-sum-receiver']`.
```
ct.tl.spatial_communication(adata,
    database_name='user_database', df_ligrec=df_ligrec, dis_thr=200, heteromeric=True)
```
## Documentation

See detailed documentation and examples at [https://commot.readthedocs.io/en/latest/index.html](https://commot.readthedocs.io/en/latest/index.html).

## References

Cang, Z., Zhao, Y., Almet, A.A. et al. Screening cell–cell communication in spatial transcriptomics via collective optimal transport. *Nat Methods* 20, 218–228 (2023). https://doi.org/10.1038/s41592-022-01728-4
