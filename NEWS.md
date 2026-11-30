# DAISIE 5.1.0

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
time-dependent models) and the data contain colonization times. In the
likelihood with a maximum colonization time and an exact treatment of earlier
colonizations, colonization is diversity dependent whatever `ddmodel` is (as
before); recolonization there follows the new rule only for `ddmodel` 11 and
21. The tests with stored values of DAISIE up to version 5.0.3 now use
`dd_recolonization = TRUE`, and each has a copy with the values for
`dd_recolonization = FALSE`.
* American English spelling (e.g. colonization) in the documentation, comments,
messages and vignettes. Identifiers, data element names and literal values are
unchanged (e.g. `all_colonisations`, the column `"Colonisation time (BP)"` and
`sigmoidal_par = 'colonisation'`).
* Assignments use `<-` instead of `=` throughout the R code, the tests and the
examples.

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
