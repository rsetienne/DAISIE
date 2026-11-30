# One simulation task of the DAISIE_A_NN training.
#   Rscript sim_task.R <number of accepted archipelagos> <first seed> <output .rds> [number of seeds of this task]
# One example (one seed):
#   1. draw the 6 parameters from the lognormal prior (prior_def.R) and, for a layout with a range of M, the number of mainland
#      species (log-uniform);
#   2. draw the sampling fraction f of the endemic species and the probability g that the colonization time of a clade of one
#      non-endemic species is known (prior_def.R);
#   3. simulate the archipelago of age 1 with DAISIE_A_nn_simulate() (the C++ core) and make it incomplete with f and g;
#   4. keep it if it has MIN_SPECIES to MAX_SPECIES species (in the phylogenies plus missing) and at most MAX_CLADES clades
#      (layout_def.R);
#   5. compute the summary statistics (DAISIE_A_nn_features(), with those of the incomplete sampling).
# The seed of every draw is stored: set.seed(seed) followed by the draws and the simulation regenerates the archipelago exactly.
# The task stops with an error if it would need more seeds than its range (the 4th argument), so that two tasks never share a seed.
suppressMessages(library(DAISIE))
a <- commandArgs(TRUE); nacc <- as.integer(a[1]); seed0 <- as.integer(a[2]); outfile <- a[3]
nseeds <- if (length(a) > 3) as.numeric(a[4]) else Inf
source("layout_def.R"); source("prior_def.R")                        # nn_sim.sh runs this from the folder with the scripts
fn <- DAISIE:::DAISIE_A_nn_feature_names(layout$n_islands, sampling = TRUE)
draw <- function() {
  th <- exp(stats::rnorm(6, prior$meanlog, prior$sdlog)); names(th) <- prior_par
  M <- if (length(layout$M) == 1) layout$M else round(exp(stats::runif(1, log(layout$M[1]), log(layout$M[2]))))
  f <- if (stats::runif(1) < P_COMPLETE) 1 else stats::runif(1, F_MIN, 1)
  g <- if (stats::runif(1) < P_COL_KNOWN) 1 else stats::runif(1, G_MIN, 1)
  list(theta = th, M = M, f = f, g = g)
}
meta_names <- c("seed", prior_par, "M", "fraction", "col_known", "species", "sampled", "missing", "clades", "unknown_col",
                "maxcount", "events")
X <- matrix(NA_real_, nacc, length(meta_names) + length(fn)); colnames(X) <- c(meta_names, fn)
i <- 0; k <- 0; nsmall <- 0; nlarge <- 0; nclades <- 0; nstop_sp <- 0; nstop_ev <- 0; t00 <- Sys.time()
while (k < nacc) {
  i <- i + 1
  if (i > nseeds) stop("the task needs more than its ", nseeds, " seeds (from ", seed0 + 1, "): enlarge SEEDS_PER_TASK in config.sh")
  seed <- seed0 + i; set.seed(seed); d <- draw()
  s <- DAISIE_A_nn_simulate(d$theta, layout, M = d$M, max_species = MAX_STOP, max_events = MAX_EVENTS,
                            sampling_fraction = d$f, colonisation_known = d$g, species_range = c(MIN_SPECIES, MAX_SPECIES))
  if (s$status == "stopped") { if (identical(s$stop_reason, "events")) nstop_ev <- nstop_ev + 1 else nstop_sp <- nstop_sp + 1; next }
  if (s$n_species < MIN_SPECIES) { nsmall <- nsmall + 1; next }
  if (s$n_species > MAX_SPECIES) { nlarge <- nlarge + 1; next }
  n_clades <- sum(vapply(s$datalist[-1], function(x) length(x$clades), 0L))
  if (n_clades > MAX_CLADES) { nclades <- nclades + 1; next }
  f <- DAISIE_A_nn_features(s$datalist)
  if (any(!is.finite(f))) stop("non-finite feature at seed ", seed)
  k <- k + 1
  X[k, ] <- c(seed, d$theta, d$M, d$f, d$g, s$n_species, round(expm1(f[["log_species"]])), round(expm1(f[["log_missing"]])),
              n_clades, round(expm1(f[["log_I_unknown"]])), round(exp(f[["log_maxcount_all"]])), s$n_events, f)
  if (k %% 5000 == 0) cat(k, "accepted,", round(as.numeric(difftime(Sys.time(), t00, units = "mins")), 1), "min\n", file = stderr())
}
res <- list(layout = layout, M = X, draws = i, nsmall = nsmall, nlarge = nlarge, nclades = nclades, nstop_species = nstop_sp,
            nstop_events = nstop_ev, secs = as.numeric(difftime(Sys.time(), t00, units = "secs")), seed0 = seed0,
            package_version = as.character(utils::packageVersion("DAISIE")))
saveRDS(res, outfile)
cat("accepted", nacc, " draws", i, " too small (<", MIN_SPECIES, "species)", nsmall, " too large (>", MAX_SPECIES, "species)", nlarge,
    " too many clades (>", MAX_CLADES, ")", nclades, " stopped at", MAX_STOP, "species alive", nstop_sp, " stopped at", MAX_EVENTS, "events", nstop_ev,
    " seconds", round(res$secs, 1), "\n")
