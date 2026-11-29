# Training a DAISIE_A_NN model (Habrok / Slurm, or one computer)

These scripts train the neural network that `DAISIE_A_NN()` uses to estimate the six rates of the archipelago model DAISIE_A (`lac`, `mu`, `K`, `gam`, `alpha`, `disp`, shared by all islands) from one archipelago dataset. The method and the scripts are ported from `BDR_NN()` of the package BDR (github.com/rsetienne/BDR, `models/training/current`): neural posterior estimation with a mixture density network (an ensemble of 5 networks, each a mixture of 8 full-covariance normal distributions on the logarithms of the parameters), trained with PyTorch on archipelagos simulated from the prior, and evaluated in base R by the package.

**One model belongs to one archipelago layout**: the number of islands, which islands are connected and how strongly, which islands the mainland reaches, the relative ages of the islands, the number of divergence steps `k`, and the number of mainland species `M` (or a range of `M`). The layout is set in `layout_def.R`, the prior in `prior_def.R`. Times are in units of the age of the oldest island: the training archipelagos have age 1, and `DAISIE_A_NN()` divides the times of the data by `island_age` and gives the rates both per archipelago age and per unit of your time.

## 1. What the chain does

1. `nn_sim.sh` / `sim_task.R`: draw the six parameters from the lognormal prior, simulate the archipelago with `DAISIE_A_nn_simulate()` (the C++ core of `DAISIE_A_sim()`, all mainland species in one call; the same result as `DAISIE_A_sim()` followed by `DAISIE_A_sim_to_datalist()`), keep it if it has `MIN_SPECIES` to `MAX_SPECIES` species (5 to 1,000), and compute the summary statistics with `DAISIE_A_nn_features()` (108 numbers for 3 islands; `90 + 5 n + n (n - 1) / 2` for `n` islands). A simulation is stopped (and counted) when more than `MAX_STOP` species are alive (5,000) or after `MAX_EVENTS` events.
2. `nn_merge.sh` / `merge_stream.R`: write all archipelagos into `X.bin` (statistics) and `Z.bin` (z = ln parameter); the last task is the held-out check set.
3. `nn_train.sh` / `train_mdn.py`: train one member of the ensemble per task (the version 4 script of BDR_NN, BDR 1.0.18, unchanged apart from comments). A member writes its state after every pass; if its job reaches the time limit it pauses and continues in the next job (`bash submit_nn.sh production` again).
4. `nn_validate.sh`: `check_r_vs_torch.R` (the base-R forward pass of the package against PyTorch; must agree to 1e-3), then `validate.R`: build the model file with `DAISIE:::DAISIE_A_nn_build_model()` and score the check archipelagos with the package's own posterior code (accuracy, coverage of 50/80/90/95% intervals, rank histograms, held-out loss, by number of species; figures in `val_figures.pdf`). The model file is `DAISIE_A_NN_<layout>_<mode>.rds`.

## 2. Once: install the package

Run the scripts inside a checkout of the DAISIE repository (branch with `DAISIE_A_NN`), on `/scratch`:

```
cd /scratch/$USER
git clone -b DAISIE_A https://github.com/rsetienne/DAISIE.git DAISIE_repo
cd DAISIE_repo/models/training
srun --time=02:00:00 --cpus-per-task=2 --mem=8GB --pty bash
bash install_DAISIE.sh          # builds and installs DAISIE from the repository two folders up; ends with check_DAISIE.R
bash check_environment.sh       # modules (R, PyTorch); every line should say OK
exit
```

Compiling DAISIE takes 10 to 30 minutes and up to a few GB of memory (hence the 8 GB). The library is `$HOME/R/DAISIE_lib_R451` (`DAISIE_LIB` in `config.sh`), separate from the library of BDR. After `git pull` (a newer DAISIE_A), run `bash install_DAISIE.sh` again.

`install_DAISIE.sh` ends with `OK: the package fits these scripts.` (`check_DAISIE.R` simulates one archipelago with a fixed seed and compares it with the numbers of the version that wrote these scripts). The modules are named at the top of `config.sh`.

## 3. Set the layout and the prior

Edit `layout_def.R` (see `?DAISIE_A_nn_layout`) and, if needed, `prior_def.R` (see `?DAISIE_A_nn_prior`). Give the layout a short `name`: it is part of the name of the model file, and `DAISIE_A_NN(layout = ...)` finds downloaded models by it. The default is the example layout `n3_line_k2`: three islands on a line, all reached from the mainland, `k = 2`, `M = 1000`.

The default prior (central 95% intervals, rates per archipelago age): `lac` and `mu` 0.1 to 100, `K` 1 to 1,000, `gam` 1e-4 to 0.1, `alpha` 0.1 to 100, `disp` 0.01 to 100. Check with a few hundred draws (the trial) that the accepted archipelagos look like your data (numbers of species, clades, endemics), and narrow or move the prior if most draws are rejected.

## 4. A small run first

```
bash submit_nn.sh trial            # 4,000 training archipelagos, 3 passes, 1 member (a test of the scripts, not a good model)
bash status_nn.sh trial
```

Look at `trial/check_r_vs_torch.log` (the log densities of R and PyTorch agree to about 1e-6 to 1e-4, as PyTorch computes in single precision; the step fails above 1e-3) and `trial/val.log` (tables). Without Slurm, on one computer:

```
NO_MODULES=1 DAISIE_LIB=<R library> PYTHON=python3 bash run_local.sh trial     # about 5 minutes
NO_MODULES=1 DAISIE_LIB=<R library> PYTHON=python3 bash run_local.sh small     # 100,000 archipelagos, 100 passes, 2 members: about two hours
```

Measured on a 2-core virtual machine for the example layout (`n3_line_k2`):

* simulation: 23 ms per draw, 49% of the draws accepted (40% have fewer than 5 species, 6% more than 1,000, 4% were stopped);
* trial: 3.4 minutes of simulation; R against PyTorch 6e-7; held-out loss 11.8 (the network has hardly started to learn);
* small (`run_local.sh small`, the simulation tasks run two at a time): 1.5 core-hours of simulation, 4.2 minutes of training per member (100 passes, 1 core), 22 s for the posteriors of the 5,000 check archipelagos (1,000 draws each). R against PyTorch 6e-5; held-out loss 3.45 (ensemble of 2). On the check archipelagos:

| parameter | MAE (log10) | 90% interval / prior 95% interval | coverage 50% | 80% | 90% | 95% |
|---|---|---|---|---|---|---|
| lac | 0.19 | 0.26 | 0.50 | 0.79 | 0.89 | 0.95 |
| mu | 0.24 | 0.33 | 0.51 | 0.81 | 0.91 | 0.95 |
| K | 0.35 | 0.45 | 0.50 | 0.79 | 0.89 | 0.95 |
| gam | 0.15 | 0.20 | 0.50 | 0.80 | 0.89 | 0.94 |
| alpha | 0.29 | 0.41 | 0.50 | 0.81 | 0.91 | 0.96 |
| disp | 0.22 | 0.23 | 0.50 | 0.81 | 0.90 | 0.95 |

  The errors fall with the number of species (MAE of lac 0.34 for 5 to 10 species, 0.06 for 300 to 1,000). K is estimated well only where it limits diversity; above that the posterior of K stays wide, as it should. The rank histograms of K and alpha are not quite flat (chi-square 29 and 32 for 9 degrees of freedom; 10 to 13 for the others): a model trained on 100,000 archipelagos is a demonstration, not a model for real use.

## 5. The real run

```
bash submit_nn.sh production
bash status_nn.sh production
```

100 simulation tasks of 50,000 accepted archipelagos (5 million; about 40 minutes each for the example layout; at most `SIM_THROTTLE` = 200 at the same time) and one task of 20,000 check archipelagos, the merge, 5 training tasks (4 cores, up to 23 hours per job, 200 passes), and the validation. The jobs are named `DAsim_<layout>`, `DAmerge_<layout>`, `DAtrain_<layout>` and `DAval_<layout>`, so they do not clash with the jobs of a BDR_NN run (`nnsim_...`). A step starts only if the step before it ended without error; running `submit_nn.sh` again skips finished pool files and finished members, and continues paused members. `bash cancel_nn.sh` cancels the jobs of the run that are still in the queue (finished work is kept).

## 6. After the run

* The model file is `DAISIE_A_NN_<layout>_production.rds`. Use it with `DAISIE_A_NN(datalist, model = "<file>")`.
* To publish it for `DAISIE_A_nn_download_model()`: copy it to `models/` as `DAISIE_A_NN_<layout>_v<n>.rds` (a new number; never replace a published file), add its md5 to `models/MD5SUMS`, and add a row (layout, version, ref, file, md5, size) to `DAISIE_A_nn_models()` in `R/DAISIE_A_nn_download.R`.
* The simulated archipelagos can be regenerated from their seeds (`meta_*.rds`): `set.seed(seed)`, the draw of `sim_task.R`, and `DAISIE_A_nn_simulate()`.

## 7. Limitations of this version

* The six rates are shared by all islands; `k`, the layout and `M` are fixed per model (a range of `M` is possible).
* Not protracted; no missing species (datasets with missing species are refused). BDR 1.0.18 handles missing species in BDR_NN with an extra input (the log of the ratio of all to sampled species) and training data with random sampling; the same could be done here.
* The data must be in the datalist format of `DAISIE_A_sim_to_datalist()` (real data: `DAISIE_A_phylo_to_clade()` per clade, non-endemic species as tips of type `"I"`).
* The lower edge of `K` is the largest number of species of one mainland species on one island minus 1 (an island never has more than `ceiling(K)` species of one mainland species); draws of the network just below it are mirrored, as in BDR_NN.

## 8. The files

| file | what it is |
|---|---|
| `config.sh` | all settings (trial, small, production), seeds, modules, library |
| `layout_def.R`, `prior_def.R` | the layout and data window, the prior |
| `install_DAISIE.sh`, `check_DAISIE.R`, `check_environment.sh` | installation and tests, run by hand once |
| `submit_nn.sh`, `status_nn.sh`, `cancel_nn.sh`, `run_local.sh` | the whole chain on Slurm, its progress, cancelling its jobs, the chain without Slurm |
| `nn_sim.sh`, `sim_task.R` | step 1: simulation |
| `nn_merge.sh`, `merge_stream.R` | step 2: merge into `X.bin`, `Z.bin` |
| `nn_train.sh`, `train_mdn.py` | step 3: training of one member |
| `nn_validate.sh`, `check_r_vs_torch.R`, `validate.R` | step 4: R against PyTorch, model file, validation |
