# Training a DAISIE_A_NN model (Habrok / Slurm, or one computer)

These scripts train the neural network that `DAISIE_A_NN()` uses to estimate the six rates of the archipelago model DAISIE_A (`lac`, `mu`, `K`, `gam`, `alpha`, `disp`, shared by all islands) from one archipelago dataset. The method and the scripts are ported from `BDR_NN()` of the package BDR (github.com/rsetienne/BDR, `models/training/v4`): neural posterior estimation with a mixture density network (an ensemble of 5 networks, each a mixture of 8 full-covariance normal distributions on the logarithms of the parameters), trained with PyTorch on archipelagos simulated from the prior, and evaluated in base R by the package. The output is a posterior distribution (draws), relative to the prior of `prior_def.R`.

**One model belongs to one archipelago layout**: the number of islands, which islands are connected and how strongly, which islands the mainland reaches, the relative ages of the islands, the number of divergence steps `k`, and the number of mainland species `M` (one number or a range). The layout and the window of the data are set in `layout_def.R`, the prior and the incomplete sampling in `prior_def.R`. Times are in units of the age of the oldest island: the training archipelagos have age 1, and `DAISIE_A_NN()` divides the times of the data by `island_age` and gives the rates both per archipelago age and per unit of your time.

**Incomplete data.** The training archipelagos are made incomplete at random, so that the model can be used for real data:

* endemic species can be missing from the phylogenies: per archipelago a sampling fraction `f` (1 with probability 0.25, otherwise uniform between 0.2 and 1; every endemic species is in the phylogenies with probability `f`, and every clade keeps at least one species in its phylogeny). The islands of the missing species are known (the element `missing` of a datalist entry holds their ranges);
* the colonization time of a clade of one non-endemic species can be unknown (`colonisation_time = NA`, `stac = 1` in DAISIE): per archipelago the probability `g` that it is known is 1 with probability 0.25, otherwise uniform between 0 and 1.

The model gets 9 more summary statistics for this (117 in all for 3 islands): the numbers of missing species (in all, per island, the ratio of all species to those in the phylogenies, the share of the mainland species with missing species), the number and share of non-endemic singletons with an unknown colonization time, and the largest number of species of one mainland species on one island with the missing species (the lower edge of `K`).

## 1. What the chain does

1. `nn_sim.sh` / `sim_task.R`: draw the six parameters from the lognormal prior, `M` (log-uniform in its range), `f` and `g`; simulate the archipelago with `DAISIE_A_nn_simulate()` (the C++ core of `DAISIE_A_sim()`, all mainland species in one call; the same result as `DAISIE_A_sim()` followed by `DAISIE_A_sim_to_datalist(prop_missing = 1 - f, prop_unknown_colonisation = 1 - g)`); keep it if it has 5 to 5,000 species (in the phylogenies plus missing; `MIN_SPECIES`, `MAX_SPECIES`) and at most 1,000 clades (colonizations with extant species; `MAX_CLADES`); compute the summary statistics with `DAISIE_A_nn_features()` (117 numbers for 3 islands; `96 + 6 n + n (n - 1) / 2` for `n` islands). A simulation is stopped (and counted) when more than `MAX_STOP` = 10,000 species are alive, or after `MAX_EVENTS` = 2e7 events.
2. `nn_merge.sh` / `merge_stream.R`: write all archipelagos into `X.bin` (statistics) and `Z.bin` (z = ln parameter); the last task is the held-out check set.
3. `nn_train.sh` / `train_mdn.py`: train one member of the ensemble per task (the version 4 script of BDR_NN, BDR 1.0.18, unchanged apart from comments). A member writes its state after every pass; if its job reaches the time limit it pauses and continues in the next job (`bash submit_nn.sh production` again).
4. `nn_validate.sh`: `check_r_vs_torch.R` (the base-R forward pass of the package against PyTorch; must agree to 1e-3), then `validate.R`: build the model file with `DAISIE:::DAISIE_A_nn_build_model()` and score the check archipelagos with the package's own posterior code (accuracy, coverage of 50/80/90/95% intervals, rank histograms, held-out loss, by number of species and by class of sampling; figures in `val_figures.pdf`). The model file is `DAISIE_A_NN_<layout>_<mode>.rds`.

## 2. Once: install the package

Run the scripts inside a checkout of the DAISIE repository (branch `DAISIE_A`), on `/scratch`:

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

`install_DAISIE.sh` ends with `OK: the package fits these scripts.` (`check_DAISIE.R` simulates one archipelago with a fixed seed, complete and incomplete, and compares it with the numbers of the version that wrote these scripts). The modules are named at the top of `config.sh`.

## 3. Set the layout, the window and the prior

Edit `layout_def.R` (see `?DAISIE_A_nn_layout`) and, if needed, `prior_def.R` (see `?DAISIE_A_nn_prior`). Give the layout a short `name`: it is part of the name of the model file, and `DAISIE_A_NN(layout = ...)` finds downloaded models by it. The default is the example layout `n3_line_k2`: three islands on a line, all reached from the mainland, `k = 2`, a mainland pool of 1,000 to 10,000 species.

The default prior (central 95% intervals, rates per archipelago age): `lac` and `mu` 0.1 to 100, `K` 1 to 1,000, `gam` 1e-4 to 1 (wide enough for up to 1,000 colonizations), `alpha` 0.1 to 100, `disp` 0.01 to 100. Check with the trial that the accepted archipelagos look like your data (numbers of species, clades, endemics, missing species), and narrow or move the prior if most draws are rejected.

## 4. A small run first

```
bash submit_nn.sh trial            # 4,000 training archipelagos, 3 passes, 1 member (a test of the scripts, not a good model)
bash status_nn.sh trial
```

Look at `trial/check_r_vs_torch.log` (the log densities of R and PyTorch agree to about 1e-6 to 1e-4, as PyTorch computes in single precision; the step fails above 1e-3), `trial/data/data_summary.txt` (how many draws were accepted and why the others were not) and `trial/val.log` (tables). Without Slurm, on one computer:

```
NO_MODULES=1 DAISIE_LIB=<R library> PYTHON=python3 bash run_local.sh trial     # about 10 minutes
NO_MODULES=1 DAISIE_LIB=<R library> PYTHON=python3 bash run_local.sh small     # 100,000 archipelagos, 100 passes, 2 members: a few hours
```

Measured on a 2-core virtual machine for the example layout (`n3_line_k2`):

* trial (`run_local.sh trial`): 8.8 minutes of simulation (8,047 draws, 62% accepted), R against PyTorch 8e-7, held-out loss 12.0 (the network has hardly started to learn);
* small (`run_local.sh small`, the simulation tasks run two at a time): 169,499 draws, 105,000 accepted (62%; 19% had fewer than 5 species, 4% more than 5,000, 3% more than 1,000 clades, and 12% were stopped at 10,000 species alive), 3.3 core-hours of simulation (113 ms per accepted archipelago), 4.5 minutes of training per member (100 passes, 1 core), 20 s for the posteriors of the 5,000 check archipelagos (1,000 draws each). 16% of the archipelagos are complete; the share of the species in the phylogenies is below 0.49 for 10% of them and below 0.25 for 1%. R against PyTorch 3e-5; held-out loss 1.84 (ensemble of 2). On the check archipelagos:

| parameter | MAE (log10) | 90% interval / prior 95% interval | coverage 50% | 80% | 90% | 95% |
|---|---|---|---|---|---|---|
| lac | 0.18 | 0.25 | 0.50 | 0.80 | 0.91 | 0.95 |
| mu | 0.18 | 0.25 | 0.51 | 0.80 | 0.90 | 0.95 |
| K | 0.37 | 0.48 | 0.49 | 0.80 | 0.90 | 0.95 |
| gam | 0.10 | 0.10 | 0.49 | 0.80 | 0.90 | 0.94 |
| alpha | 0.25 | 0.35 | 0.50 | 0.81 | 0.91 | 0.95 |
| disp | 0.21 | 0.22 | 0.50 | 0.80 | 0.91 | 0.95 |

  The coverage of the 90% intervals is 0.89 to 0.93 for every parameter in each class of sampling (complete; more than 80%, 50 to 80% and less than 50% of the species in the phylogenies). The errors fall with the number of species (MAE of lac 0.38 for 5 to 10 species, 0.05 for 1,000 to 5,000). K is estimated well only where it limits diversity; above that the posterior of K stays wide, as it should. The rank histograms are nearly flat (chi-square 7 to 24 for 9 degrees of freedom; 95% limit 16.9): a model trained on 100,000 archipelagos is a demonstration, not a model for real use.

## 5. The real run: 20 million archipelagos

```
bash submit_nn.sh production
bash status_nn.sh production
```

* 400 simulation tasks of 50,000 accepted archipelagos (20 million; at most `SIM_THROTTLE` = 200 at the same time) and one task of 100,000 check archipelagos. Measured here: about 115 ms per accepted archipelago, so about 1.6 hours per task and 640 core-hours in all (the time per archipelago varies a lot: those with thousands of species take seconds).
* The merge (about 9.4 GB of statistics in `X.bin`), 5 training tasks (4 cores, 32 GB, 100 passes: about 1.93 million weight updates, as in BDR_NN version 3; expected 5 to 10 hours per member; a member that is not finished when its job ends pauses and continues when you run `bash submit_nn.sh production` again), and the validation.
* The jobs are named `DAsim_<layout>`, `DAmerge_<layout>`, `DAtrain_<layout>` and `DAval_<layout>`, so they do not clash with the jobs of a BDR_NN run (`nnsim_...`). A step starts only if the step before it ended without error; running `submit_nn.sh` again skips finished pool files and finished members, and continues paused members. `bash cancel_nn.sh` cancels the jobs of the run that are still in the queue (finished work is kept).

## 6. After the run

* The model file is `DAISIE_A_NN_<layout>_production.rds`. Use it with `DAISIE_A_NN(datalist, model = "<file>")`.
* To publish it for `DAISIE_A_nn_download_model()`: copy it to `models/` as `DAISIE_A_NN_<layout>_v<n>.rds` (a new number; never replace a published file), add its md5 to `models/MD5SUMS`, and add a row (layout, version, ref, file, md5, size) to `DAISIE_A_nn_models()` in `R/DAISIE_A_nn_download.R`.
* The simulated archipelagos can be regenerated from their seeds (`meta_*.rds`): `set.seed(seed)`, the draws of `sim_task.R`, and `DAISIE_A_nn_simulate()`.
* Which summary statistics matter: `Rscript importance.R DAISIE_A_NN_<layout>_production.rds $RUN/val_val.rds $RUN/importance 20000 2` (in this folder; needs only R). The script regenerates the check archipelagos from their seeds, gives the gradient sensitivity of the trained network per statistic and per group, and retrains a smaller network with all statistics, without each group and with each group alone, to measure how much information each group carries. It writes tables (`_importance_groups.csv`, `_importance_statistics.csv`) and heat maps (`_importance.pdf`). With 2 cores it takes about 40 minutes for the simulations (once) and 45 minutes for the rest.

## 7. Limitations of this version

* The six rates are shared by all islands; `k` and the layout are fixed per model (`M` can be a range).
* Not protracted.
* Incomplete data: endemic species missing from the phylogenies (islands known) and non-endemic singletons with an unknown colonization time. Not covered: missing species whose islands are not known, missing non-endemic species, endemic singletons with an unknown colonization time (`stac = 5` in DAISIE), and clades of which no species is in a phylogeny.
* The data must be in the datalist format of `DAISIE_A_sim_to_datalist()` (real data: `DAISIE_A_phylo_to_clade()` for clades with a phylogeny, `DAISIE_A_singleton_clade()` for clades of one species, non-endemic species as tips of type `"I"`, missing endemic species as ranges in the element `missing` of their mainland species).
* The lower edge of `K` is the largest number of species of one mainland species on one island (the missing species included) minus 1 (an island never has more than `ceiling(K)` species of one mainland species); draws of the network just below it are mirrored, as in BDR_NN.

## 8. The files

| file | what it is |
|---|---|
| `config.sh` | all settings (trial, small, production), seeds, modules, library |
| `layout_def.R`, `prior_def.R` | the layout and data window, the prior and the incomplete sampling |
| `install_DAISIE.sh`, `check_DAISIE.R`, `check_environment.sh` | installation and tests, run by hand once |
| `submit_nn.sh`, `status_nn.sh`, `cancel_nn.sh`, `run_local.sh` | the whole chain on Slurm, its progress, cancelling its jobs, the chain without Slurm |
| `nn_sim.sh`, `sim_task.R` | step 1: simulation |
| `nn_merge.sh`, `merge_stream.R` | step 2: merge into `X.bin`, `Z.bin` |
| `nn_train.sh`, `train_mdn.py` | step 3: training of one member |
| `nn_validate.sh`, `check_r_vs_torch.R`, `validate.R` | step 4: R against PyTorch, model file, validation |
| `importance.R` | after the run: which summary statistics the trained network uses and how much information each group carries |
