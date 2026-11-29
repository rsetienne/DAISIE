# One simulation task of the DAISIE_A_NN training.
#   Rscript sim_task.R <number of accepted archipelagos> <first seed> <output .rds>
# One example: draw the 6 parameters from the lognormal prior (prior_def.R) and, for a layout with a range of M, the number of
# mainland species (log-uniform); simulate the archipelago of age 1 (DAISIE_A_nn_simulate(), the C++ core); keep it if it has
# MIN_SPECIES to MAX_SPECIES species (layout_def.R); compute the summary statistics (DAISIE_A_nn_features()).
# The seed of every draw is stored: set.seed(seed) followed by draw() and the simulation regenerates the archipelago exactly.
suppressMessages(library(DAISIE))
a <- commandArgs(TRUE); nacc <- as.integer(a[1]); seed0 <- as.integer(a[2]); outfile <- a[3]
source("layout_def.R"); source("prior_def.R")                        # nn_sim.sh runs this from the folder with the scripts
fn <- DAISIE:::DAISIE_A_nn_feature_names(layout$n_islands)
draw <- function() {
  th <- exp(stats::rnorm(6, prior$meanlog, prior$sdlog)); names(th) <- prior_par
  M <- if (length(layout$M) == 1) layout$M else round(exp(stats::runif(1, log(layout$M[1]), log(layout$M[2]))))
  list(theta = th, M = M)
}
meta_names <- c("seed", prior_par, "M", "species", "clades", "maxcount", "events")
X <- matrix(NA_real_, nacc, length(meta_names) + length(fn)); colnames(X) <- c(meta_names, fn)
i <- 0; k <- 0; nsmall <- 0; nlarge <- 0; nstop <- 0; t00 <- Sys.time()
while (k < nacc) {
  i <- i + 1; seed <- seed0 + i; set.seed(seed); d <- draw()
  s <- DAISIE_A_nn_simulate(d$theta, layout, M = d$M, max_species = MAX_STOP, max_events = MAX_EVENTS)
  if (s$status != "ok") { nstop <- nstop + 1; next }
  if (s$n_species < MIN_SPECIES) { nsmall <- nsmall + 1; next }
  if (s$n_species > MAX_SPECIES) { nlarge <- nlarge + 1; next }
  f <- DAISIE_A_nn_features(s$datalist)
  if (any(!is.finite(f))) stop("non-finite feature at seed ", seed)
  k <- k + 1
  X[k, ] <- c(seed, d$theta, d$M, s$n_species, round(expm1(f[["log_clades"]])), round(exp(f[["log_maxcount"]])), s$n_events, f)
  if (k %% 5000 == 0) cat(k, "accepted,", round(as.numeric(difftime(Sys.time(), t00, units = "mins")), 1), "min\n", file = stderr())
}
res <- list(layout = layout, M = X, draws = i, nsmall = nsmall, nlarge = nlarge, nstop = nstop,
            secs = as.numeric(difftime(Sys.time(), t00, units = "secs")), seed0 = seed0,
            package_version = as.character(utils::packageVersion("DAISIE")))
saveRDS(res, outfile)
cat("accepted", nacc, " draws", i, " too small (<", MIN_SPECIES, "species)", nsmall, " too large (>", MAX_SPECIES, "species)", nlarge,
    " stopped (more than", MAX_STOP, "species alive or", MAX_EVENTS, "events)", nstop, " seconds", round(res$secs, 1), "\n")
