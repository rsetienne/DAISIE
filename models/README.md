# Trained models of `DAISIE_A_NN()`

This folder holds trained neural networks for `DAISIE_A_NN()`, which estimates the rates of the archipelago model DAISIE_A from one archipelago dataset. It is **not** part of the R package (the folder is listed in `.Rbuildignore`). One model belongs to one archipelago layout (`DAISIE_A_nn_layout()`); the scripts that train a model for any layout are in `training/` (start with `training/README.md`).

Download a published model once from R:

```r
library(DAISIE)
DAISIE:::DAISIE_A_nn_models()                     # the models that this version of the package knows
DAISIE_A_nn_download_model("<layout name>")       # asks where to save, or use dest = or options(DAISIE.model_dir = "<folder>")
```

The file is checked against the md5 checksum stored in the package before it is kept. `DAISIE_A_NN(datalist, layout = <layout>)` finds a downloaded model by itself in the folder of the option `DAISIE.model_dir` or in the user data folder of R; or give the file with `model =`.

## The files

No production model has been published yet. `MD5SUMS` lists the checksums of the published files.

## Adding a model

1. Save the file here as `DAISIE_A_NN_<layout>_v<n>.rds` (a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to a table here.
2. Add a row to `DAISIE_A_nn_models()` in `R/DAISIE_A_nn_download.R`: the layout name, the version, the branch (`ref`), the file name, the md5 checksum and the size in bytes.
3. Commit. The package downloads from `https://raw.githubusercontent.com/rsetienne/DAISIE/<ref>/models/<file>` and, if the file is not there, from the branch `develop`.
