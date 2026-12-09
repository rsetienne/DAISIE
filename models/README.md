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

`MD5SUMS` lists the checksums of the published files.

| file | layout | version | md5 | size (bytes) |
|---|---|---|---|---|
| `DAISIE_A_NN_n3_line_k2_v1.rds` | `n3_line_k2` | v1 | `6023dcb056b08884c5443ac5855af102` | 5328448 |

`DAISIE_A_NN_n3_line_k2_v1.rds`: the example layout of `training/layout_def.R` (three islands on a line, all reached from the mainland, `k = 2`, 1,000 to 10,000 mainland species) and the default prior of `training/prior_def.R`; 5 networks trained on 20 million archipelagos with 5 to 5,000 species, at most 1,000 clades and incomplete sampling (DAISIE 5.3.0, December 2026). Validation on 100,000 held-out archipelagos (1,000 posterior draws each):

| parameter | MAE (log10) | 90% interval / prior 95% interval | coverage 50% | 80% | 90% | 95% |
|---|---|---|---|---|---|---|
| lac | 0.17 | 0.23 | 0.502 | 0.804 | 0.902 | 0.950 |
| mu | 0.16 | 0.22 | 0.498 | 0.802 | 0.903 | 0.952 |
| K | 0.35 | 0.47 | 0.497 | 0.798 | 0.901 | 0.952 |
| gam | 0.10 | 0.10 | 0.501 | 0.802 | 0.901 | 0.949 |
| alpha | 0.24 | 0.34 | 0.497 | 0.803 | 0.905 | 0.955 |
| disp | 0.20 | 0.21 | 0.502 | 0.803 | 0.905 | 0.953 |

The coverage of the 90% intervals is 0.895 to 0.909 for every parameter in every class of size (5 to 10 up to 1,000 to 5,000 species) and of sampling. The errors fall with the number of species (MAE of `lac` 0.38 for 5 to 10 species, 0.03 for 1,000 to 5,000). `K` is only estimated well where it limits diversity; elsewhere its posterior stays close to the prior. R and PyTorch agree to 5.8e-5; held-out loss 0.878 (ensemble; members 0.926 to 0.931).

## Adding a model

1. Save the file here as `DAISIE_A_NN_<layout>_v<n>.rds` (a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to a table here.
2. Add a row to `DAISIE_A_nn_models()` in `R/DAISIE_A_nn_download.R`: the layout name, the version, the branch (`ref`), the file name, the md5 checksum and the size in bytes.
3. Commit. The package downloads from `https://raw.githubusercontent.com/rsetienne/DAISIE/<ref>/models/<file>` and, if the file is not there, from the branch `develop`.
