# DAISIE 5.5.10

* A misspelt `function_to_optimize` or `sampling` in `CS_version` was
ignored without a warning: `function_to_optimize = "DAISIE-DE"` (as in the
old optimization vignette) computed the standard DAISIE likelihood, and
`sampling = "Rho"` gave n-sampling. `DAISIE_loglik_CS()`,
`DAISIE_ML()`/`DAISIE_ML_CS()`, `DAISIE_MW_ML()`, `DAISIE_SR_ML_CS()` and
`create_CS_version()` now stop with an error unless `function_to_optimize`
is `"DAISIE"`, `"DAISIE_approx"` or `"DAISIE_DE"` and `sampling` is `"n"` or
`"rho"`. `DAISIE_SR_ML_CS()` also stops for `"DAISIE_approx"` and
`"DAISIE_DE"`, which the shift model does not compute (it computed the
standard likelihood instead). `DAISIE_DE_loglik_CS()` likewise stops unless
its argument `sampling` is `"n"` or `"rho"`.
* `DAISIE_loglik_CS()` and `DAISIE_ML()` with
`function_to_optimize = "DAISIE_DE"` and no `sampling` in `CS_version`
stopped with "missing value where TRUE/FALSE needed"; they now use
n-sampling, the default of `create_CS_version()`.
* `/doc/` (made by `devtools::build_vignettes()`) is added to `.gitignore`.

# DAISIE 5.5.9

* The vignettes `demo_sim`, `demo_optimize`, `demo_CSvsIW` and `stac_key`
are merged into one vignette, "Introduction to DAISIE"
(`vignette("DAISIE_intro", package = "DAISIE")`), with a table of contents.
It covers the island data (data table, datalist and `stac`), simulation
(constant rates, diversity dependence, two types of clades, the
time-dependent model and realized rates), maximum likelihood (including the
D–E approach) and the comparison of clade-specific and island-wide
diversity dependence for the *Eleutherodactylus* frogs. Errors in the old
vignettes are corrected: the D–E example used
`function_to_optimize = "DAISIE-DE"`, which is not an option, and so
computed the standard likelihood (the option is `"DAISIE_DE"`); the
island-wide simulation of the frogs overwrote the clade-specific one, so
only one of them was plotted; the example of a higher rate of cladogenesis
for the Darwin's finches used the same rate for both types and referred to
replicate 15 of 10. The frogs are now simulated with 10 replicates, as the
other examples, instead of 100, to keep the vignette fast.
* `DAISIE_plot_island()` printed the number of species (`n=`) and of missing
species (`m=`) of a clade so close together that they overlapped each other
and the point of the clade; they are now printed in two lines above the
point.
* The vignette outputs (`vignettes/*.html` and `vignettes/*.R`) are no longer
tracked; `R CMD build` makes them. The figures of the vignettes are in
`vignettes/figures/`.
* The README links to the new vignette, the FAQs and DAISIE_A.
* Removed the unused files `doc/DAISIE_macOS.md` (the links to it in this
file point to an earlier commit and keep working), `pics/Codecov.png`,
`pics/TravisCI.png` and the empty `R/.gitignore`.

# DAISIE 5.5.8

* `TRAISIE_sim_CS()` lost species: when a mainland species colonized the
island again after its earlier colonists had become endemic species (no
non-endemic species left), `TRAISIE_create_island()` made a clade for each
colonization but returned only the first, so the species of the other
colonizations were missing from the island (they were still counted in
`stt_all`). In a test with one mainland species (cladogenesis 1.2,
extinction 0.3, colonization 0.2, 3 time units), 17 of 122 islands with
species lost 1 to 73 species. All these clades are now kept as separate
clades of the island (each with its own phylogeny, traits and root state);
`not_present_by_state` still counts mainland species, so such an island
has more clades than mainland species present. The number of species at
the present of `stt_all` is now always that of the clades (a non-endemic
species of a clade with `stac = 3` is not in its branching times, as in
DAISIE).
* `DAISIE_sim_MW()` ignored its argument `divdepmodel` and always simulated
clade-specific diversity dependence; `divdepmodel = "IW"` now simulates
island-wide diversity dependence (other values give an error). The table of
local parameters in its messages is printed with one line per island
(before, all values were printed without separators).
* `DAISIE_plot_input()` could fail when `age` was omitted and a clade's
crown coincided with island emergence. Crown nodes now stay distinct
when they have the same age. Colonization times are matched to clades
by name, including when the input list is out of alphabetical order.
* Removed the unused direct dependency on `subplex`. The `subplex`
optimization method is available through `DDD::optimizer()`.

# DAISIE 5.5.7

* Bug fixes found with the tests of 5.5.6:
  * `DAISIE_A_phylo_to_clade()` numbered the parents of the nodes wrongly
  (the parent numbers were shifted by one node, because `ifelse()` got a
  vector without the root), so the clade had another topology than the tree
  (for example, in `((a,b),c)` the parent of `c` was the node of `a` and
  `b`). Its node table now also has the column `species` (the tip labels,
  instead of `label`), as the clades of `DAISIE_A_sim_to_datalist()`: the
  likelihood (`DAISIE_A_loglik()`) finds the species with this column, and
  stopped with "A clade without species" for every clade made with
  `DAISIE_A_phylo_to_clade()` or `DAISIE_A_singleton_clade()` (whose species
  is now 1 instead of `NA`). Clades from a tree now give the same likelihood
  as the simulated clades they came from.
  * `DAISIE_count_species()`: an island without species stopped the function
  (as the first island) or gave the clade sizes of the previous island and
  vectors of the wrong length; a list with one island was taken for one
  island.
  * `DAISIE_numcol_dist()` (internal) mixed the probabilities of the times in
  the distribution of the number of colonizations; `pC` is now a matrix with
  one row per time, as in `DAISIE_numcol()`. `DAISIE_KLdist()` (internal)
  gave `NaN` when the ODE solver gave tiny negative probabilities.

# DAISIE 5.5.6

* More tests (no changes to the code of the package):
  * The plot tests that were skipped ("Plots: Run and manually inspect
  output") now draw on a device without a file (helper
  `local_null_device()`); new tests of `DAISIE_plot_stt()` and
  `DAISIE_convert_to_classic_plot()` with two types of species and two trait
  states, `DAISIE_plot_comparison_stts()`, `DAISIE_plot_island()`,
  `DAISIE_plot_age_diversity()` and `DAISIE_plot_input()` (the last one only
  where ggtree is installed).
  * `test-DAISIE_PEI.R`: `DAISIE_probdist()`, `DAISIE_convertprobdist()`,
  `DAISIE_margprobdist()`, `DAISIE_numcol()` and the internal
  `DAISIE_numcol_dist()` and `DAISIE_KLdist()`, checked against
  `DAISIE_ExpEIN()` and the binomial distribution.
  * `test-DAISIE_unused_helpers.R`: the internal functions that no other
  function calls (`quantiles()`, `order_pars1()`, `remove_empty_elements()`,
  `DAISIE_A_is_connected()`, `DAISIE_A_components()`, the TRAISIE stationary
  weights, `add_brt_table_old()`, `DAISIE_make_archipelago()` and
  `DAISIE_make_global()`).
  * `DAISIE_count_species()`, `DAISIE_sim_trait_dep_2K()`, a short run of
  `DAISIE_sim_MW()` and the local rates of all its models,
  `TRAISIE_sim_CS()` with clades (its event loop and the trees of the clades
  had no test), `create_pars()`, `create_CS_version()`, `are_area_pars()`,
  `are_trait_pars()`, `are_hyper_pars()`.

# DAISIE 5.5.5

* Tests for the code of versions 5.5.0 to 5.5.4 that the tests did not reach
(measured with covr: 82% of the new lines were covered, now 99%), which
also raise the coverage of the package from 81% to 85%:
  * `test-DAISIE_ML_nan.R`: a loglikelihood that cannot be computed (NaN)
  is set to -Inf, counted and reported in all ML functions;
  `DAISIE_ml_trace()` at verbose = 2.
  * `test-DAISIE_ML_short_runs.R`: short optimizations (one parameter, few
  iterations) with `DAISIE_SR_ML_CS()`, `DAISIE_MW_ML()`, the relaxed-rate
  model (`DAISIE_ML4()`), `TRAISIE_ml()`, the equilibrium model
  (`eqmodel = 1`), two types of species with `cond = 1`, DAISIE_DE with
  equal extinction rates, and `DAISIE_A_ML()`.
  * `test-DAISIE_eq.R`: the parameters of `DAISIE_eq()` (all eqmodels) give
  the equilibrium of the deterministic model.
  * `test-DAISIE_loglik_output.R`: the loglikelihoods of the clades and the
  island at verbose = 3 (one and two types, time-dependent, DAISIE_DE,
  shifts), the messages about numerical problems (`checkprobs()`,
  `logcondprob()`, island-wide conditioning), `DAISIE_ode_FORTRAN()`, and
  the errors returned by a parallel worker.
  * More tests of `DAISIE_realized_rates()` (models per replicate, invalid
  models, triangular ontogeny, diversity-dependent recolonization, event
  records of the GW and IW models, adaptive sliding windows at the start and
  end of the history) and of `DAISIE_plot_area()` and the internal ggplot2
  plots used by `DAISIE_plot_pc_rates()`.
* `DAISIE_realized_rates()`: the computation of the times at which the
expected number of events is reached is in separate internal functions
(tested directly); the unused argument `settings` of an internal function
is removed. Its tests use the C++ simulation where the R simulation is not
needed (9 s instead of 54 s without the CI-only test).

# DAISIE 5.5.4

* New exported function `DAISIE_plot_area()`: plots the area of an island
from its emergence to the present (`current_island_age`), given the area
parameters (`create_area_pars()`), the island ontogeny and the sea level, as
used by `DAISIE_sim_time_dep()`. Times of submergence and emergence by the
sea level are found exactly. It returns the area through time invisibly. The
internal ggplot2 version used by `DAISIE_plot_pc_rates()` is now called
`DAISIE_ggplot_area()`.
* Vignette 'Demo simulating islands': the area plot uses `DAISIE_plot_area()`
instead of internal functions; the age of the island is called
`current_island_age`; `par(op)` removed (knitr resets the graphical
parameters after each chunk); explanation of how the confidence intervals of
the realized rates are computed. `vignettes/demo_sim.R` and
`vignettes/demo_sim.html` updated.
* Vignettes 'Demo simulating islands' and 'DAISIE_A': symbols are written in
italics (with Unicode Greek letters) instead of LaTeX, which was shown as
raw code (e.g. `\(N\)`) when MathJax could not be loaded.
* `DAISIE_realized_rates()`: the documentation explains the confidence
intervals (exact Poisson intervals divided by the exposure).
* Documentation of `island_ontogeny`: removed the outdated statement that
time-dependent estimation is not available (it is, in `DAISIE_ML_CS()`).

# DAISIE 5.5.3

* Vignette 'Demo simulating islands' (`demo_sim`): new examples on the
time-dependent model (`DAISIE_sim_time_dep()`, an island whose area grows and
erodes, with a plot of the area through time) and on the realized rates
(`DAISIE_realized_rates()`, compared with the rates of the model, including
how the jump of the extinction rate at submergence is handled).

# DAISIE 5.5.2

* New function `DAISIE_realized_rates()`: the realized per-lineage rates of
colonization (per mainland species), cladogenesis, extinction (per island
species) and anagenesis (per non-endemic species) in a simulation, estimated
by counting the events in time windows and dividing by the time the lineages
at risk spent on the island, for each replicate, with 95% confidence
intervals. For comparison it gives the per-lineage rates of the model in the
same windows, along the simulated history (realized diversity and island
area), with the parameters of the simulation or with other parameters, e.g.
estimated with `DAISIE_ML()` (one set for all replicates or one per
replicate). By default the windows are adaptive: each one ends where the
model expects 25 events (`n_min`), or earlier, before the rate of the model
changes by more than 10% (`max_change`) within it; the windows divide the
island age (`method = "tiled"`) or overlap (`method = "sliding"`).
Alternatively a window width can be given.
* `DAISIE_sim_time_dep()` and `DAISIE_sim_cr()` (CS, IW and GW, one type of
species, R and C++ code): new argument `record_events`. With `TRUE` each
replicate stores its events (time, type, and the numbers of species and
non-endemic species of the clade, island or guild before and after the
event) and the settings of the simulation in `[[1]]$event_record`, for
`DAISIE_realized_rates()`. The events are decoded from the
species-through-time table of each clade, which has one row per event. The
default `FALSE` leaves the output unchanged.

# DAISIE 5.5.1

* Continuous integration: the test-coverage job compiles the C, C++ and
Fortran code with optimization (`-O2`) instead of covr's default `-O0`, with
which the ODE solvers were 10 to 15 times slower (the coverage of the
compiled code is still measured), and the package is compiled with four
processes (`MAKEFLAGS=-j4`) in the test-coverage and R CMD check jobs.

# DAISIE 5.5.0

* Maximum likelihood: when the ODE solver fails for a parameter set (too many
steps, no new step size found, step size underflow, singular matrix), the
loglikelihood of that parameter set is -Inf, so that the optimizer moves
on, in all ML functions (`DAISIE_ML()` with all
`function_to_optimize` and `datatype` options, `DAISIE_ML_IW()`,
`DAISIE_SR_ML()`, `DAISIE_MW_ML()`, `TRAISIE_ml()` and `DAISIE_A_ML()`).
Before, only `DAISIE_ML()` with island ontogeny did this; the other functions
stopped with an error such as "cpp_daisie_cs_runmod: too many steps" and
returned nothing. Other errors still stop the optimization. The number of
such parameter sets is reported at the end of the optimization (`verbose`
0 or higher), each parameter set with the error at `verbose` 2 or higher.
* Bug fix: when a deSolve solver (`methode = "lsodes"`, `"lsoda"`, `"ode45"`
etc.) stopped before the end of the integration interval, it only gave a
warning, and the likelihood functions used the state at the time where it
stopped as the solution at the end of the interval, giving a wrong
loglikelihood. Such failures are now detected and treated as solver failures
(an error in the likelihood functions, -Inf during maximum likelihood).
* Parallel computation of the likelihood: an error for one clade or island on
a worker process is passed on as an error (or as -Inf when it is a solver
failure during maximum likelihood) and no longer switches off parallel
computation for the rest of the R session.
* The output of the maximum likelihood functions (`DAISIE_ML()`,
`DAISIE_ML_IW()`, `DAISIE_SR_ML()`, `DAISIE_MW_ML()`, `TRAISIE_ml()` and
`DAISIE_A_ML()`) is set by `verbose` in the same way for all of them; each
level includes the output of the lower levels:
  * `-1`: nothing (only warnings, e.g. when the optimization has not
  converged).
  * `0` (default): which parameters are optimized and which are fixed, the
  loglikelihood at the initial values, the maximum likelihood estimates and
  the maximum loglikelihood, and the number of parameter sets whose
  loglikelihood could not be computed and was set to -Inf.
  * `1`: the iterations of the optimizer (with `optimmethod = "subplex"`,
  which reports nothing itself, a line each time a higher loglikelihood is
  found).
  * `2`: one line per likelihood evaluation with the optimized parameters
  and the loglikelihood.
  * `3`: the loglikelihood of each clade and island, notes on numerical
  problems, and the progress of the computation.

  Changes from before: the default `0` now prints a summary (use `-1` for no
  output); `DAISIE_ML()` printed nothing at `0`, while `DAISIE_ML_IW()`,
  `DAISIE_SR_ML()` and `DAISIE_MW_ML()` printed the initial loglikelihood at
  every level. The iterations of the optimizer were printed at `1`; the
  estimates were printed at `2` (`DAISIE_SR_ML()`: always), and the
  loglikelihood of each clade and island (now level 3) at `2`, without a
  line with the parameters of the model (now level 2). `TRUE` and `FALSE`
  mean `1` and `-1`; `TRAISIE_ml()` and `DAISIE_A_ML()` had a logical
  `verbose` with default `FALSE` and now have default `0`. The progress bar
  of `DAISIE_MW_ML()` with the undocumented `verbose = 0.5` is now part of
  level 3. The parameter names are those of the model (e.g. `mu_E` and
  `mu_NE` for `DAISIE_DE`, `gamma[2]` for a parameter of the second island
  with `datatype = "multiple"`). The documentation of `verbose` is the same
  for all ML functions.
* Bug fixes in the output of the maximum likelihood functions: the
loglikelihoods of the clades were not shown when they were computed in
parallel (they are now printed by the main process); the line with the
parameters of an island gave the warning "The vectors of parameters and
parameter names have different lengths" for the time-dependent model, the
IW model and two types of species; the rate-shift likelihood printed
"Numerical issues encountered." for every clade when `verbose` was not 0,
also without numerical problems; the relaxed-rate model printed "NA in
loglik encountered" at `verbose = 0` (with `cat()`); `datatype = "multiple"`
and the time-dependent model did not show which parameters are optimized and
fixed; parameter values that cause numerical problems gave a message in some
functions and a warning (not shown during the optimization with subplex) in
others; the note that conditioning on one colonist with two types of species
means two colonists was printed for every likelihood evaluation, and is now
printed once; `DAISIE_SR_ML()` with an initial loglikelihood of -Inf gave a
message instead of a warning. When `function_to_optimize = "DAISIE_DE"` is
asked to optimize the extinction rate of non-endemics while
`equal_extinction = TRUE`, this is now a warning instead of a message.
* New argument `max_steps` of `DAISIE_ML()`, `DAISIE_SR_ML()` and
`DAISIE_MW_ML()`: the maximum number of steps of the C++ ODE solvers of the
clade-specific likelihood (`methode = "odeint::..."`) for one integration
during the optimization. A lower limit than the default 1e6, e.g. 1e5, avoids
spending a long time on parameter sets with very large rates (see the
documentation); such parameter sets get loglikelihood -Inf. The limit set by
`DAISIE_CS_max_steps()` is restored at the end. `DAISIE_CS_max_steps()`
without argument returns the current limit (it had no default), and the
limit now also applies to the worker processes of parallel computation.

# DAISIE 5.4.0

* The first trained model of `DAISIE_A_NN()` is published:
`DAISIE_A_NN_n3_line_k2_v1.rds` (5.3 MB) for the example layout `n3_line_k2`
(three islands on a line, all reached from the mainland, `k = 2`, 1,000 to
10,000 mainland species), trained on 20 million simulated archipelagos with
incomplete sampling. `DAISIE_A_nn_download_model("n3_line_k2")` downloads it.
On 100,000 held-out archipelagos the 90% credible intervals contain the true
rate in 90.1% to 90.5% of the cases, and the mean absolute errors of the
posterior medians (log10) are 0.17 (`lac`), 0.16 (`mu`), 0.35 (`K`), 0.10
(`gam`), 0.24 (`alpha`) and 0.20 (`disp`). Printing a model gave the size of
the reference sample for the range warnings (at most 500,000) as the number of
training archipelagos.
* New vignette "DAISIE_A: simulating archipelagos and estimating their rates"
(`vignette("DAISIE_A", package = "DAISIE")`): describing an archipelago,
simulating it with `DAISIE_A_sim()`, plotting the species through time, the
composition of the islands and a clade with the ranges of its species, making
a datalist from a simulation or from phylogenies, estimating the rates with
`DAISIE_A_NN()` (also with diversity dependence and incomplete data), and
comparing with maximum likelihood (`DAISIE_A_ML()`). The vignette is
precomputed from `vignettes/DAISIE_A.Rmd.orig`, because it needs the trained
model and a maximum likelihood fit that takes more than an hour.
* `plot.DAISIE_A_nn()`: the marginal plots show the posterior density with the
credible interval shaded, the median and the prior, in a window around the
posterior (the posterior was often a single bar of the histogram over the
prior range), with a legend below the panels. The axes of the marginal and
pairs plots are logarithmic but labelled with the values of the parameters
(e.g. 0.1, 1, 10) instead of their log10, and the parameters are labelled
with their symbols (lambda^c, mu, K, gamma, alpha and delta for `lac`, `mu`,
`K`, `gam`, `alpha` and `disp`). New arguments `per_time` (rates per unit of
your own time), `marks` (reference values, such as true values or other
estimates, drawn as vertical lines) and `labels` (other axis labels).

* Bug fix in the bounds on the island area used by the time-dependent
simulation (`DAISIE_sim_time_dep()`, R and C++): with a sinusoidal sea level
the area has several local maxima and minima, but `get_global_max_area()` and
`get_global_min_area()` used a local optimizer. The maximum could be too low
(e.g. 563.7 instead of 653.4 for a triangular ontogeny with sea-level
change), so that the simulation stopped with "Rate exceeds its upper bound".
The extremes are now found on a grid with at least 100 points per sea-level
cycle that includes the peak of the triangular ontogeny, refined around each
local extreme; the area bounds of the time windows are refined in the same
way.
* Bug fix in `DAISIE_DE_loglik_CS()`: conditioning on at least `cond`
colonists was only applied for `cond = 1`. It now uses the same conditioning
as `DAISIE_loglik_CS()` for all values of `cond`, also for two types of
species (at least one colonist of each type). With `cond = 0` and zero
immigration the loglikelihood was `NaN`.
* `DAISIE_loglik_CS()`, `DAISIE_DE_loglik_CS()` and `DAISIE_SR_loglik_CS()`:
without immigration, the probability that a mainland lineage is not on the
island is 1 (`DAISIE_loglik_CS()` gave -Inf for an empty island). The
loglikelihood is -Inf when the data have fewer colonists than required by
`cond`, or when the conditioning event is impossible (no immigration),
instead of a finite or infinite value.
* `DAISIE_DE_loglik_CS()`: a clade with a recorded branching event and
cladogenesis rate 0 has loglikelihood -Inf; with missing species all
n-sampling methods failed with an error.
* `TRAISIE_loglik_CS()` accepts an island without colonists (loglikelihood
-Inf with `cond = 1`), as simulated by `TRAISIE_sim_CS()` with `cond = 0`.
* The simulations (`DAISIE_sim_cr()`, `DAISIE_sim_time_dep()`,
`DAISIE_sim_cr_shift()`, `DAISIE_sim_relaxed_rate()`,
`DAISIE_sim_trait_dep()`, `DAISIE_sim_trait_dep_2K()`, `TRAISIE_sim_CS()`)
stop with an error when conditioning on `cond` colonists can never be met
(fewer mainland species than `cond`, or no immigration and no species present
at the start), instead of repeating the simulation forever.
* The worker processes for parallel computation load DAISIE from the same
library as the calling session, also when it was loaded with
`library(DAISIE, lib.loc = ...)` from a library that is not in `.libPaths()`,
and check that they did.

# DAISIE 5.3.0

* New archipelago model DAISIE_A (functions with prefix `DAISIE_A_`; model
version 10, divergence states). Each lineage has a range (a set of islands);
lineages colonize single islands from the mainland, disperse between islands
(along a line, a ring, all pairs or a general connectivity matrix), go extinct
locally and speciate within islands (budding; `clado_single = "split"` gives
DAISIE's cladogenesis for single-island lineages), with clade-specific
diversity dependence per island for the events that add a species. Every pair
of adjacent islands in a range, and every pair of the mainland and an island
of a non-endemic, has a divergence state 0..`k` that advances at rate `alpha`
and is reset to 0 by gene flow (dispersal, colonization); when the network of
pairs below `k` falls apart the lineage splits at once (speciation between
islands; anagenesis when the mainland separates from all islands of a
non-endemic). Ranges that lose a connecting island keep gap pairs. Islands can
emerge (`island_ages`) and submerge (`submergence_ages`). `DAISIE_A_sim()`
simulates the model in C++ (`use_cpp = FALSE` runs the R reference
implementation, which gives identical output for the same seed);
`protracted = TRUE` adds protracted within-island speciation and dates nodes
at the start of divergence. With one island and `k = 1` the model is DAISIE
with anagenesis rate `alpha`. `sampler = "tree"` selects the events with sum
trees instead of a list of all events, which is faster for large clades. `DAISIE_A_plot_stt_islands()` plots
per-island species-through-time curves. The likelihood is to follow.
* `DAISIE_A_NN()`: neural posterior estimation of the six rates of DAISIE_A
(`lac`, `mu`, `K`, `gam`, `alpha`, `disp`, shared by all islands) from one
archipelago dataset, ported from `BDR_NN()` of package BDR: an ensemble of
mixture density networks (mixtures of 8 full-covariance normal distributions on
the logarithms of the rates) is trained on archipelagos simulated from a
lognormal prior and evaluated in base R from a model file. One network is
trained per archipelago layout (`DAISIE_A_nn_layout()`: islands, connectivity,
mainland reach, relative island ages, `k`, number of mainland species or a
range of it), with the training chain for Slurm (or one computer) in
`models/training` of the repository (by default 20 million archipelagos with 5
to 5,000 species and up to 1,000 colonizations); trained models are not part
of the package (`DAISIE_A_nn_download_model()` downloads published ones with an
md5 check). The data can be incomplete: endemic species missing from the
phylogenies (with the islands on which they occur) and non-endemic species with
an unknown colonization time (`stac = 1` in DAISIE), for a model trained with
incomplete sampling. `DAISIE_A_nn_features()` computes the summary statistics
(117 for three islands), `DAISIE_A_nn_simulate()` simulates an archipelago for
the training (all mainland species in one call of the C++ core; the same
datalist as `DAISIE_A_sim()` followed by `DAISIE_A_sim_to_datalist()`), and
`DAISIE_A_nn_prior()` defines the prior. The C++ core has new limits on the
number of lineages and events (internal).
* `DAISIE_A_sim_to_datalist()`: new argument `prop_unknown_colonisation`, the
probability that the colonization time of a clade of one non-endemic species is
unknown (`NA`). New function `DAISIE_A_singleton_clade()` for clades of one
species in real data.
* `DAISIE_A_loglik()` and `DAISIE_A_ML()`: the exact likelihood of DAISIE_A
(version 10) where the lineages of a mainland species evolve independently given
their configurations, and its maximization. Method `"DE"` handles any number of
islands without diversity dependence (`K = Inf`): D-E equations over the lineage
configurations (range and divergence states of the tracked pairs), integrated
backward along the phylogenies with the mainland species followed across its
successive colonizations (recolonization of a single-island non-endemic starts a
new clade), island emergence and submergence, missing species by sampling
fractions per range, and a non-endemic species with an unknown colonization
time. Method `"Q"` handles one island with a finite carrying capacity, any `k`,
budding or split, by the Q-approach of DAISIE (missing species exactly as in
DAISIE). With one island, `k = 1` and `clado_single = "split"` both equal
DAISIE (`DAISIE_DE_loglik()`, and `DAISIE_loglik_CS()` with ddmodel 11 and
`dd_recolonization = FALSE`); method `"DE"` also agrees with the master
equation of the model for two islands, with emergence and submergence. Several
islands with a finite carrying capacity have no exact likelihood (use
`DAISIE_A_NN()`). `DAISIE_A_loglik_size()` gives the number of equations,
which grows quickly with the number of islands and `k`; `DAISIE_A_loglik()`
warns above `warn_equations` (2,000) and refuses above `max_equations`
(20,000). A generic C++ integrator of the equations (odeint) is internal.

* Faster likelihood computations for large data sets. The likelihoods of the
colonist lineages (clades) are computed in parallel on worker processes that
are started once and kept alive during the whole maximum likelihood
optimization (instead of being started for every likelihood evaluation, as
`DAISIE_MW_ML()` did). The clades that take longest to compute (measured in
the previous evaluation) are started first, and in `DAISIE_MW_ML()` and
`DAISIE_ML()` with `datatype = "multiple"` the clades of all islands are
distributed together. New arguments `parallel` and `cpus` of `DAISIE_ML()`
and `DAISIE_SR_ML()`; with `parallel = "auto"` (default) the workers are only
started when a likelihood evaluation takes longer than 0.5 seconds (option
`DAISIE.parallel_threshold`), and `cpus = NULL` (default) uses
`DAISIE_available_cores()`. New functions `DAISIE_parallel_start()` and
`DAISIE_parallel_stop()` keep workers alive across likelihood computations
outside an optimization. The sockets to the workers use TCP_NODELAY, which
removes a delay of about 40 ms per message. Parallel and serial computation
give identical results. Packages foreach and doParallel are no longer needed.
* Identical clades (same status, branching times, number of missing species
and type) are computed only once in `DAISIE_DE_loglik_CS()`,
`DAISIE_SR_loglik_CS()` and `TRAISIE_loglik_CS()`, as they already were in
`DAISIE_loglik_CS()`, which now finds them by hashing instead of comparing
each clade with all earlier ones. For the IW model with recolonization
(`CS_version$model = 0`) clades are only considered identical if their
colonization histories are identical too.
* Bug fix in `DAISIE_DE`: the likelihood variables of the D-E equations decay
along the branches, and were integrated without rescaling. When they fell
below the absolute tolerance of the ODE solver (e.g. non-endemic species with
a high anagenesis rate), the step size control ignored them and the result
was wrong (for a non-endemic species colonizing 2 time units ago with
lambda^a = 40, the loglikelihood was -42.3 instead of -85.6). When the
loglikelihood of a clade was below about -745 (large endemic clades), the
likelihood underflowed to zero, the loglikelihood was -Inf and with missing
species all n-sampling methods failed. The likelihood variables are now
rescaled during the integration and the log of the scale factor is kept
separately, also in the power series, Cauchy integral and numerical
differentiation methods for missing species.
* `DAISIE_MW_ML()`: the check for rates larger than 1e10 used only the last
island; it now uses all islands.
* Documentation: alpha (and x) in `DAISIE_sim_MW()` was described with the
wrong sign. Colonization is gamma_0 * distance^-alpha in both the simulation
and `DAISIE_MW_ML()`, so a positive alpha means that colonization decreases
with distance; extinction is mu_0 * area^-x. In `DAISIE_MW_ML()`, beta is the
exponent of distance (not of 1/distance) for anagenesis, and the output
column for alpha was documented as y.

* New triangular island ontogeny (`island_ontogeny = "triangle"` or `2`): the
island area grows linearly from 0 at the island's birth to `max_area` at
`proportional_peak_t * total_island_age`, then declines linearly to
`current_area` at the present (`calc_Atriangle()`). It can be used in the
time-dependent simulation (`DAISIE_sim_time_dep()`, R and C++), in the
likelihood (`DAISIE_loglik_CS()` and `DAISIE_loglik_all()` with `pars2[5] =
2`, R and C++ solvers) and in `DAISIE_ML_time()`, also together with sea-level
change. The peak must lie after the island's birth and before the present, and
`current_area` cannot be larger than `max_area`.

# DAISIE 5.2.0

* Bug fix in the trait-dependent simulation with two carrying capacities
(`DAISIE_sim_trait_dep_2K()`, `K2` in `trait_pars`): the transition rate from
state 2 to state 1 was limited by `K2` instead of the carrying capacity of
state 1, `K`, because `get_trans_rate()` read `trait_pars$K`, which does not
exist and partially matched `trait_pars$K2`. It now uses `K`, in R (new
argument `K1` of `get_trans_rate()`) and in the C++ simulation engine.
Simulations with `K2` change.
* Bug fix in the trait-dependent simulations (`DAISIE_sim_trait_dep()`,
`DAISIE_sim_trait_dep_2K()`): if no clade was present on the island,
`not_present` was `M` instead of `M + M2`, leaving out the mainland species of
trait state 2.
* TRAISIE: `TRAISIE_calc_ml()` is renamed to `TRAISIE_ml()`. New
`TRAISIE_sim_CS()` simulates the clade-specific trait-dependent model with
hidden states. `TRAISIE_loglik_CS()` gains `sampling = "n"` (numbers of
missing species per observed trait state, besides the sampling fractions of
`sampling = "rho"`), with three methods to integrate over the unknown traits
of the missing species (`n_integration = "power_series"`, the default,
`"grid"` or `"hcubature"`, which needs the suggested package cubature), and
test dataset `datalist_test_TRAISIE_n`. It now handles stac 3 (recolonization)
and uses the mainland pool sizes per state when the datalist gives them. Bug
fixes in the TRAISIE likelihood: a missing factor `E` in the cladogenesis term
of the C++ right-hand side (interval 3); the R right-hand sides (used with the
deSolve methods) lacked the colonization terms of the mainland ancestor that
the C++ ones have; the initial conditions for stac 3 without branching times
(`DM3` in `TRAISIE_get_initial_conditions2()`) used a vector in a sequence
(`:`); `TRAISIE_logp0()` ignored its `atol` and `rtol`; and the conditioning
on at least one colonization (`cond = 1` or `"proper_cond"`) was not applied.
* Bug fix in the older C++ simulator `daisie_sim_rcpp()`
(`src/DAISIE_sim.cpp`): the sea-level amplitude was read from
`area_pars["amplitude"]`, a name that `create_area_pars()` does not create; it
is now read from `area_pars["sea_level_amplitude"]`.
* Bug fixes in the rate-shift likelihood `DAISIE_SR_loglik_CS()` for a maximum
colonization time (stac 1, 5 to 9). It used an older treatment that differed
from `DAISIE_loglik_CS_M1()`: for stac 1 and 5 with a maximum colonization
time younger than the island age the colonizations before that time were not
excluded properly, the conversion at the first branching time of stac 6 and 7
was weighted differently (by 0.4 in the log-likelihood with constant rates),
and stac 8 and 9 were not handled at all but gave a value (wrong by up to
3.9). It now does the same as `DAISIE_loglik_CS_M1()`, with the exact
two-dimensional system integrated on both sides of the shift. Without a shift
the two now agree for all stac, and with a shift the likelihood of an unknown
colonization time equals the likelihood with a known colonization time
integrated over the window (new tests). Also, an interval that started or
ended exactly at the shift time stopped with an error.
* Bug fix in the clade-specific likelihood with a maximum colonization time
younger than the island age (and, since the fix for non-oceanic islands
below, equal to the island age on a non-oceanic island), for stac 1, 5, 6, 7,
8 and 9: the exact system that keeps track of species that descend from
colonizations before and after the maximum colonization time
(`DAISIE_loglik_rhs_precomp2()`) used linear diversity dependence in
cladogenesis and colonization and a constant extinction rate whatever
`ddmodel` was. It now uses the rates of `ddmodel`, from the same function as
the other systems. Log-likelihoods change by up to 0.03 (ddmodel 1), 0.07
(ddmodel 2 and 21) and 0.17 (ddmodel 3) in the tests; ddmodel 11 is
unchanged, and with ddmodel 0 the value of K no longer matters.
* Bug fix for ddmodel 1 (only cladogenesis is diversity dependent): the
clade-specific likelihood (`DAISIE_loglik_CS_M1()`, `DAISIE_loglik_CS_shift()`
and `DAISIE_SR_loglik_CS_M1()`) truncated the number of species at
ceiling(K) + 1, whatever `pars2[1]` was, as for ddmodel 11. With ddmodel 1
colonization and anagenesis are not diversity dependent, so the mainland
species can recolonize and become endemic again any number of times and the
number of species that are not in the data is not bounded by K; the
probability beyond the truncation was lost. The likelihood was too low, by
less than 1e-4 for typical parameters but by 0.1 to 1 in the log-likelihood
when colonization and anagenesis are fast compared to K (for example lac 0.5,
mu 0.3, K 3, gam 1, laa 1.5 on an island of age 10). The truncation at K is
now used for ddmodel 11 only; for ddmodel 1 `pars2[1]` is used, as for the
other ddmodels.
* Bug fix in the clade-specific likelihood of an endemic clade with a maximum
colonization time (stac 6 and 7). At the first branching point the cladogenesis
rate was evaluated as if no species were in the data (`k1 = 0`) instead of the
colonist (`k1 = 1`), so it was taken at one species too few. This changes
`DAISIE_loglik_CS_M1()`, also in the time-dependent model, only when
cladogenesis is diversity dependent (finite `K`); with constant rates the
result is unchanged. In `DAISIE_loglik_CS_shift()` the same applied, and in
addition the probabilities of stac 6 and 7 were converted twice at the first
branching point and Q^1_{M,n} for n > 0 was set to zero at the maximum or
minimum colonization time (stac 6 to 9); there results change also with
constant rates. The likelihood of stac 6 and 7 now equals that of stac 2 and 3
integrated over the colonization time, and the rate-shift likelihood without a
shift equals `DAISIE_loglik_CS_M1()` (new tests). Stored test values for stac 6
and 7 were updated.
* Bug fix for ddmodel 3 (extinction depends on the number of species): in the
clade-specific likelihood the extinction of the non-endemic mainland species
in the equation for Q^k_n was evaluated for one species too many (mu_{n+k+2}
instead of mu_{n+k+1}), in the R, C++ and Fortran right-hand sides (not in the
system for a maximum colonization time, which was right). Likelihoods with
ddmodel 3 change by about 0.01 to 0.03; other ddmodels are not affected.
* Bug fix in the clade-specific likelihood with a maximum colonization time
younger than the island age (exact two-dimensional system): at the conversion
to the one-dimensional system the last column of Q^0_{n1,n2} and
Q^{M,0}_{n1,n2} was not cleared after the shift, so its unweighted values
entered the sums. This is an error at the edge of the truncated state space;
it matters mainly for stac 9 with a small K (3e-3 in the log-likelihood for
K = 3, 3e-6 for K = 6, 3e-11 with constant rates).
* Bug fix for `function_to_optimize = "DAISIE_approx"` with a maximum
colonization time younger than the island age (stac 6 to 9): at the minimum
colonization time or the first branching time Q^1_{M,n} for n > 0 was set to
zero instead of Q^{M,0}_n, as it is in the branch for a maximum colonization
time equal to the island age. Log-likelihoods change by 0.01 to 0.04, also
with constant rates. The exact likelihood (`"DAISIE"`) is not affected.
* Non-oceanic islands (`probability_of_init_presence` > 0) with a maximum
colonization time equal to the island age (stac 1, 5 to 9): the shortcut for
a maximum colonization time equal to the island age counted a species that is
present at the start of the island as the colonist, unlike the exact
calculation for a maximum colonization time younger than the island age and
unlike the comment in the code, so that the likelihood jumped (by up to 0.2 in
the log-likelihood) at the island age. The exact calculation is now used
whenever `probability_of_init_presence` > 0; oceanic islands are not affected.
* Recolonization is no longer diversity dependent by default. Recolonization,
the colonization of the island by a mainland species that is already present as
a non-endemic species, resets the colonization time of that species but does
not add a species, so it now occurs at rate `gam` per such mainland species, in
the simulations (R and C++) and in all likelihoods (clade-specific, also with a
maximum colonization time, time-dependent, rate shifts, island-wide with all
three `rhs` methods). Colonization by a mainland species that is not present as
a non-endemic is diversity dependent as before. Previous versions multiplied
recolonization by the same diversity-dependence factor; this is restored with
`dd_recolonization = TRUE`:
  * for the clade-specific likelihood and maximum likelihood functions
  (`DAISIE_loglik_CS()`, `DAISIE_ML_CS()`, `DAISIE_ML()`, `DAISIE_SR_ML_CS()`,
  `DAISIE_MW_ML()`, ...) as an element of `CS_version`:
  `CS_version = create_CS_version(dd_recolonization = TRUE)`;
  * for the island-wide likelihood (`DAISIE_loglik_IW()`, `DAISIE_ML_IW()`) and
  the simulations (`DAISIE_sim_cr()`, `DAISIE_sim_time_dep()`,
  `DAISIE_sim_cr_shift()`, `DAISIE_sim_trait_dep()`,
  `DAISIE_sim_trait_dep_2K()`, `DAISIE_sim_relaxed_rate()`, `DAISIE_sim_MW()`)
  as the argument `dd_recolonization`.

  The default is `dd_recolonization = FALSE`. Results differ only when
colonization is diversity dependent (`ddmodel` 11 or 21, finite `K`, and in the
time-dependent models) and the data contain colonization times. This also
holds for the likelihood with a maximum colonization time and an exact
treatment of earlier colonizations (see the bug fix for ddmodel 1, 2, 3 and 21
above). The tests with stored values of DAISIE up to version 5.0.3 now use
`dd_recolonization = TRUE`, and each has a copy with the values for
`dd_recolonization = FALSE`.
* American English spelling (e.g. colonization) in the documentation, comments,
messages and vignettes. Identifiers, data element names and literal values are
unchanged (e.g. `all_colonisations`, the column `"Colonisation time (BP)"` and
`sigmoidal_par = 'colonisation'`).
* Assignments use `<-` instead of `=` throughout the R code, the tests and the
examples.

* DAISIE_loglik_IW() and DAISIE_ML_IW(): new argument `rhs` to save memory in
large island-wide (IW) problems. The default, `rhs = "tables"`, is the existing
method and has not changed. With `rhs = "direct"` the right-hand side of the
ODEs and the event steps between the ODE segments (colonization, speciation,
first speciation in a clade) are computed on the fly in C++
(src/DAISIE_IW_direct.cpp) from the state itself (n1, n2 and the configuration
of the open clades), instead of from coefficient tables and the matrix `ki` that
are built in R for every segment. The state numbering is the same as for the
tables, and the likelihood is the same (the same up to the last digits in the
tests). It is only available for the C++ solvers (`methode = "odeint::..."`),
and stops with an error if the state space has more than 2^31 - 1 states (the
number of states is n1 x n2 x 2^(number of clades that are open at the same
time), with n1 and n2 at most `pars2[1]`). In our benchmarks (Linux, 2 cores, `odeint::runge_kutta_fehlberg78`) the
peak memory above the baseline was about 180 bytes per state with `"direct"`
against 400 to 450 bytes per state with `"tables"` for 3 to 6.5 million states;
the rest is the memory of the solver itself, which does not depend on `rhs`.
The aim is memory, not speed; in these benchmarks the runs were also faster.
With `rhs = "compact"` (a variant of `"direct"`, same arithmetic) the states
with probability exactly 0 are in addition not stored: for a finite K' these are
the states with n1 + n2 > ceiling(K') - k, where k is the number of events
(colonizations and speciations) so far, so the stored state space is a triangle
that gets smaller with every event. It gives the same likelihood as `"direct"`
(the same to the last digit in the tests), saves nothing for K' = Inf or when
`pars2[1]` is less than about half of K', and is not available for
`methode = "odeint::rosenbrock4"` (its sparse Jacobian assumes the full box).
In our benchmarks with `pars2[1]` equal to K' and 0.9 to 15 million states in the
box, the peak memory above the baseline was 0.25 to 0.65 times that of `"direct"`
(for example 329 against 1176 MB for 12 open clades and K' = 40; the rest is
again the memory of the solver); it also ran faster there, but speed is not the
aim.
* DAISIE_DE: the n-sampling likelihood of clades with missing species is now
computed by default with a truncated power series. All state variables of the
D-E equations are propagated as power series in the initial value of E, so the
coefficient that gives the likelihood with exactly `m` missing species follows
from a single real-valued solve of a system that is `m + 1` times larger
(C++/odeint, or deSolve for the other methods). This is exact up to the
integration tolerance and typically 10 to 70 times faster than the Cauchy
contour integral, which needs many complex-valued solves. The Cauchy integral
and numerical (central or forward) differentiation remain available through the
new argument `n_method` of `DAISIE_DE_loglik_CS()` (`"power_series"`,
`"cauchy"`, `"central"`, `"forward"`), the element `n_method` of `CS_version`
and the new argument `n_method` of `create_CS_version()`. If the chosen method
fails, the next one in this order is tried. With `sampling = "rho"`, `n_method`
is not used and is set to `NA` automatically (its default is then `NA`).
* DAISIE_DE: an endemic clade with a maximum colonization time and a single
sampled species (stac 6 with two branching times, e.g. Turnagra in the New
Zealand birds data) is now treated as an endemic singleton with a maximum
colonization time (stac 5), as in `DAISIE_loglik_CS()`. Previously its
log-likelihood was `-Inf` (rho-sampling) or an error (n-sampling).
* Fixed a memory-protection error in the C++ simulation engine
(`src/DAISIE_sim_engine.cpp`, used by the simulations with `use_rcpp = TRUE` and
non-oceanic islands): the result could be garbage collected while R's random
number state was saved at the end of the call, which could crash R or corrupt
the simulated data.

# DAISIE 5.0.0

* The C++ simulator is now available for all simulation models through the
`use_rcpp` option (default `FALSE`, so the R implementations remain the
default): `DAISIE_sim_time_dep()` (CS, IW and GW, including island ontogeny and
sea level), `DAISIE_sim_cr_shift()`, `DAISIE_sim_trait_dep()`,
`DAISIE_sim_trait_dep_2K()`, the deprecated split-rates simulation and
`DAISIE_sim_MW()`; `DAISIE_sim_cr()` with non-oceanic initial species now also
uses it (previously these were ignored by the C++ simulator). The new engine
(src/DAISIE_sim_engine.cpp) uses R's random number generator in the same order
as the R code, so with the same seed the R and C++ implementations return
identical simulations. The C++ code is faster, especially for time-dependent
simulations.
* `methode = "odeint::rosenbrock4"` now uses a sparse (banded) Rosenbrock
solver written for DAISIE (src/DAISIE_stiff.h) instead of the dense
boost::odeint implementation (still available when compiling with
`-DDAISIE_DENSE_ROSENBROCK4` as `"odeint::rosenbrock4_dense"`). The sparse solver is about 100 times faster on CS
systems and is also available for the time-dependent, DAISIE_DE, TRAISIE and
IW models (IW uses a structure-aware sparse Jacobian and a sparse LU).
* DAISIE includes an updated DAISIE_DE which allows for a faster computation of the likelihood
when the clade-level carrying capacity K is infinite. DAISIE_DE allowed for
identifying bugs in the original DAISIE code which have now been fixed.

# DAISIE 4.6.0

* DAISIE now computes the log-likelihood of a mainland species that colonizes 
the island but leaves no descendants, including cases with infinite carrying
capacity. (@Dehayem, @HHildenbrandt, @rsetienne)
* Various documentation changes (@Dehayem, @rsetienne #178)
* In the standard CS case, the default optimizer is now `simplex`. It remains
`subplex` for other cases.
* Some MW tests were shortened so the test suite runs faster in CI 
(@Neves-P #179)
* New option to save simulation output in chunks for `DAISIE_sim_cr_cs()`.

# DAISIE 4.5.0

* Fix bugs in likelihood calculation for IW model
* Fix bug in loglikelihood calculation for high lambda
* Update documentation
* Fixes to CRAN DOI links (@joshlambert, luislvalente, @Neves-P #170, #171)
* Adds DAISIE_FAQ vignette by @luislvalente as in https://github.com/joshwlambert/DAISIEprep/pull/55
  (@luislvalente, @joshlambert #168)

# DAISIE 4.4.1

* Fix bug in the calculation of shift loglikelihoods.
* Fix bug where parameters being optimized could incorrectly be `Inf` #159 #160 (@joshwlambert).
* `DAISIE_SR_loglik_CS_M1()` is now `DAISIE_loglik_CS_shift()`.
* New pkgdown website.
* Several improvements to the relaxed rate code.


# DAISIE 4.4.0

* No longer include patched version of `boost/numeric/odeint/stepper/bulirsch_stoer.hpp`,
address the issue by passing previously uninitialized variable as `boost::units::quantity<boost::units::si::dimensionless, double>`.
* Document return type of exported Rcpp functions.
* Move all internal non-error printing to console `message()` and `warning()`. 
Add internal functions to address this. `verbose` variable is now numeric, 
varying from 0 to 3. Increasing values increase amount of messages to be 
printed. Change default of printing some output to golden rule of silence 
`verbose == 0`. To print again, set `verbose >= 1`.
* Remove calls to `options(warn = -1)` that suppress warnings in non standard 
way. Use `suppressWarnings()` where appropriate.
* Safely restore graphics settings after plot.
* Fix references in `DESCRIPTION`.
* Remove internal (unnecessary) calls to internal functions via `:::`.
* No longer use roxygen2 tag `internal` to document without index but use
`noRd` instead. `are_area_pars()` is now internal.
* Replace `\dontrun` examples in documentation with `\donttest`. Speed up 
examples.
* License package C++ source files as BSL-1.0 (c) Hanno Hildenbrandt, FORTRAN 
files as BSL-1.0 (c) Rampal S. Etienne.
* Add `LICENSE.note`, `inst/COPYRIGHTS` to clarify license and copyrights. Pipe
such files in `DESCRIPTION`.

# DAISIE 4.3.4

* Require C++17 via `CXX_STD` flag on Makevars[.win].
* Add SystemRequirements: C++17 to DESCRIPTION as for that standard 
"Writing R Extensions" requires it be explicitly stated.
* Depends on R (>= 4.2.0) due to C++17 requirement on Windows due to Rtools 4.0,
which is used for R 4.0-4.1. Toolchain for Rtools 4.0 is gcc 8.3 but "GCC 9.1 
was the first release with non-experimental C++17 support". as per 
https://gcc.gnu.org/.

# DAISIE 4.3.3

* Address problem detected by valgrind: unitialized member variable 
bulirsch_stoer<>::m_dt_last.
  * Patched version of `boost/numeric/odeint/stepper/bulirsch_stoer.hpp`. This
  is done by including the patched header file `src/patched_bulrisch_stoer.h` 
  before `boost/numeric/odeint` to shadow 
  `boost/numeric/odeint/stepper/bulrisch_stoer.hpp`
  The issue is *not* fixed in BOOST_VERSION == 1.81.0.
  Must check for fixes in upcomming boost (BH) releases.
* Fix tab spacing in `src/DAISIE_loglik_rhs_FORTRAN.f95`.
* Re-implement clang16 `-D_HAS_AUTO_PTR_ETC` flag fix via Makevars[.win] to 
comply with CRAN requests and to force C++ standard C++14 without using 
SystemRequirements line in DESCRIPTION, at CRAN's request.
* Skip plotting tests that cause problems in headless systems. These should
be run manually.
* Skip tests of as-of-now experimental steppers from ODEINT rosenbrock4 and 
adams bashfort moulton 1 because they are too slow.

# DAISIE 4.3.2

* Apply CRAN suggested fixes to clang16 issues with deprecated C++ functions included the Boost library, which are used in some of the stepper functions.
  * Add config.h in a macro, checking for, and setting, `_HAS_AUTO_PTR_ETC` and `BOOST_NO_AUTO_PTR`.
  * Change SystemRequirements in DESCRIPTION from C++17 to C++14.
This same fix was applied in package `'DDD'` version 5.2.1.

# DAISIE 4.3.1

* Fix issue that prevented 'covr' from running correctly.
* Depend on R >= 4.1.0, C++17.
* Tests of `DAISIE_ML_*()` and integration tests don't run on CRAN due to too long runtime.

# DAISIE 4.3.0

* Due to recent changes in CRAN policy that result in warnings due to the use of Rcpp related packages that link to libraries that use `sprintf` ('Rcpp' and 'BH'), 'DAISIE' now requires Rcpp v(>= 1.0.10) and BH v(>= 1.81.0-1). See https://github.com/RcppCore/Rcpp/pull/1236 and https://github.com/eddelbuettel/bh/pull/90 respectively. Also require package 'DDD' v(>= 5.0.0).
* Add code for the trait-dependent simulations considering two carrying capacities for each trait state.
* Improvements to the relaxed rate model fitting procedure.
* Add `DAISIE_count_species()` to count the number of species in a datalist or simulated data.
* Simply printing code by wrapping multiple instances into `print_parameters_and_loglik()`.
* Overall documentation improvements and updated references.
* Bug fix in `DAISIE_sim_cr_iw()`, which wrongly computed number of species at present. #147
* Improve the likelihood calculation. Fixed incorrect likelihood present for  type 2 case CS model inference if the values of lambda were high, in the C++ implementation.
* Overhaul GHA workflows to be more up to date and more conservative when to run. Feature branches require the tag
[run ci] be added to the commit message to run.

# DAISIE 4.2.1

* Bug fixes in `DAISIE_loglik_CS()`on the likelihood code for the continental sampling (probability of initial presence on the island).
* Bug fix in the `DAISIE_sim_cr_iw()` so replication works correctly.

# DAISIE 4.2.0

* Important bugfixes on estimation when data contains a lineage or a clade for 
which (see `stac_key` vignette for details on each case):
  * The divergence time is unknown but known to have occurred *after* a 
  specific point in time in the island's existence.
  * The divergence time is unknown but known to have occurred *before* a 
  specific point in time in the island's existence (usually known when dated 
  population level phylogenetic data is available).
* Improve and finalize the continental island estimation scenario, when there 
are initially species present on the island on inception. 
* Improve tests related to the two points above.
* Remove DAISIE time dependent estimation code for now to ease work on the remaining
code. Development will proceed separately.
* Rate computations in simulation are first calculated per lineage, to then be 
calculated per island. This will be needed for time dependent estimation later on.
* Improve zenodo metadata.
* Add `methode = "odeint::adams_bashforth_moulton_X"` to the list of available
numeric integrators for parameter estimation.


# DAISIE 4.1.1

* Correctly use `is.data.frame()` rather than `class(foo) == "data.frame"` to satisfy CRAN note.

# DAISIE 4.1.0

* Rework IW simulation code to:
    * Produces full stt tables.
    * Can run with conditioning on number of surviving species to the present.
* Added `DAISIE_CS_max_steps()` to manually change the maximum number of integration steps for the CS C++ integrators.
* Renamed and reworked simulation architecture.
* Renamed `totaltime` to `total_time`.
* Integrators from package `'deSolve'` are reinstated as the default ODE solvers.
* Added stac_key vignette detailing possible statuses of colonist lineages.
* Use LazyData.

# DAISIE 4.0.5

**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* CS model can be fit with C++ code, similarly to the IW model since version v3.2.0. To do so, set `methode` to:
    * `"odeint::runge_kutta_cash_karp54"`
    * `"odeint::runge_kutta_fehlberg78"` [default]
    * `"odeint::runge_kutta_dopri5"`
    * `"odeint::bulirsch_stoer"`

without the `odeint::`-prefix, the `deSolve::ode` method is assumed. `deSolve::ode` using `"lsodes"` is still the default, as before. Make sure `CS_version = 0` (default) to use C++ ODEINT numerical integration.
* Better handling of number of threads to use with `DAISIE_IW_num_threads()` for ML estimation of the IW model when more threads are available.
* Fixes to numerical instability in conditional probability calculation in the IW model when the probability of extinction is very close to 1.
* Introduce an approximation when the log conditional likelihood cannot be computed and add message when this is triggered.

# DAISIE 4.0.2
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4813095.svg)](https://doi.org/10.5281/zenodo.4813095)

**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* Suggest ggtree >= 3.0.0.

# DAISIE 4.0.1
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4813094.svg)](https://doi.org/10.5281/zenodo.4813094)

**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* Fix possibility of fitting CS model with IW likelihood on simulated data by setting `CS_version = 0`. Improve `CS_version` documentation.

# DAISIE 4.0.0
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4813090.svg)](https://doi.org/10.5281/zenodo.4813090)

**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* Fix bug when calculating conditional probabilities, which are now correctly calculated from island age to the present.
* Fix bug when calculating probabilities upon migration, which assumed no recolonization was possible in the CS model. Handling recolonization in the same manner is not possible for the IW model, so an approximation is now made. The influence of the bug and of the approximation in the IW model is expected to be minimal, particularly in cases where the colonization rate is low. Such cases of low colonization are the norm.
* Add `num_cycles` argument to ML functions, allowing to specify how many cycles the optimizer should take. Defaults to 1.
* Minor vignette corrections.
* Improve README.md documentation.

# DAISIE 3.2.1
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4633441.svg)](https://doi.org/10.5281/zenodo.4633441)

**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* Minor documentation improvements.

# DAISIE 3.2.0
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4630604.svg)](https://doi.org/10.5281/zenodo.4630604)


**N.B.: MacOS users may experience issues when installing DAISIE, especially when on MacOS Big Sur. If that is you case, please see [here](https://github.com/rsetienne/DAISIE/blob/6da0e3f65680d5f237345ef80935bda7541cf230/doc/DAISIE_macOS.md) for detailed installation instructions.**

* `DAISIE_loglikg_IW()` is now more efficient and numerically stable. Numerical integration is now done via C++ with package `odeint`.
* Add relaxed rate capabilities (both inference and simulations). Relaxed rate models allow for parameters to not be static, but to be sampled by specific probability distributions.
* Introduce `MinAge` data status in DAISIE data objects. A status containing `MinAge` sets a lower boundary for colonization in situations when the precise colonization time is unknown. This is interpreted by `DAISIE_dataprep()` so that the information is passed on to the likelihood optimization functions. See the `DAISIE_dataprep()` help page for more details. In the back-end this results in new `stac` values 8 and 9.
* Bug fix of "bug 2" in the bug report manuscript. This bug was present in `DAISIE_ONEcolonist()` when recolonization occurs. It has now been fixed so that the colonization and branching times are stored in the way that we now think is the best for it to be dealt with in the likelihood code. In recolonization cases, `$other_clades_same_ancestor` renamed to `$all_colonisations`. #125
* Fix bug which occurs rarely, when computing log conditional probabilities. Only applicable to ML code running with `cond`.
* Removed deprecated legacy functions. Removed all functions named `DAISIE_*_VERSION_NUMBER()` and all `DAISIE_calc_*_rate()` funcions and `get_brts_mya()`. #126
* Made some functions internal, as they should be. `DAISIE_make_global()` and `create_island()` are now internal. #127
* @HHildenbrandt is now an author.
* Added @xieshu95's and @joshwlambert's ORCIDs.
* Added a `NEWS.md` file to track changes to the package.

# DAISIE 3.1.0
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4054059.svg)](https://doi.org/10.5281/zenodo.4054059)

* Expands the possibility of conditioning simulations and MLE of the CS model on the number of colonizing lineages. 

* In simulation and ML functions, the `cond` argument can now be greater than one. A non-zero `cond` signifies that the ML or simulation is conditioned on having at least `cond` colonizations on the island.

* Implements #121, at sim and ML level.

* Add BugReports, Website and missing ORCID in DESCRIPTION.

# DAISIE 3.0.1
* Correct @joshwlambert's name in `DESCRIPTION`.
* `DAISIE_sim_relaxed_rate()` input is closer to `DAISIE_ML()` input.
* Documentation improvements.
* Tweak Makevars.

# DAISIE 3.0.0
* Major revamp to simulation code. Simulations now accessed using `DAISIE_sim_*()` syntax.
* Constant rate, time-dependent, trait-dependent, and (multiple) split-rate available.
* Relaxed-rate inference available in `DAISIE_ML_CS()`.
* Improved vignettes documenting CS and IW cases.
* Full stt can be returned by setting `sample_freq = Inf` in `DAISIE_sim_*()` functions.
* Optional plotting with `DAISIE_plot_input()`. (Requires additional dependencies).
* Back-end architecture improvements.

# DAISIE 2.0.1
Minor update to v2.0: when empty islands are simulated the output list contains only one element instead of two (where the second indicated stac = 0, i.e. no surviving colonization).

# DAISIE 2.0

Contains the functions used in:

* Valente L., Etienne R.S., Garcia-R J.C. (2019) Deep macroevolutionary impact of humans on New Zealand's unique avifauna. Current Biology , 29, 2563-2569.e4. https://doi.org/10.1016/j.cub.2019.06.058

* Valente L., Phillimore A.B., Melo M. et al. (2020) A simple dynamic model explains the diversity of island birds worldwide.  Nature , 579, 92–96. https://doi.org/10.1038/s41586-020-2022-5

* Hauffe T, Delicado D, Etienne R.S. and Valente L. (2020) Lake expansion elevates equilibrium diversity via increasing colonization. Journal of Biogeography. https://doi.org/10.1111/jbi.13914
