# Tests that the installed DAISIE can be used by the scripts of this folder.  It changes nothing.   Rscript check_DAISIE.R
# Prints the version, whether the functions that the scripts call exist, and a small simulation whose result must be the one of the
# version that wrote these scripts (38 species and the same summary statistics, also with incomplete sampling: the simulation, the
# sampling and the statistics must not change
# between versions, or the archipelagos of a run could no longer be regenerated from their seeds).  Stops with an error (exit code 1)
# at the first difference, so that nothing is submitted with a package that does not fit.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(DAISIE))
bad <- character(0); say <- function(...) cat(..., "\n", sep = "")
say("DAISIE ", as.character(packageVersion("DAISIE")))
ns <- asNamespace("DAISIE")
fun <- c("DAISIE_A_sample_clade", "DAISIE_A_nn_layout", "DAISIE_A_nn_prior", "DAISIE_A_nn_simulate", "DAISIE_A_nn_features", "DAISIE_A_nn_feature_names",
         "DAISIE_A_nn_same_layout", "DAISIE_A_nn_read_member", "DAISIE_A_nn_logp", "DAISIE_A_nn_build_model", "DAISIE_A_nn_posterior",
         "DAISIE_A_nn_outside_range", "DAISIE_A_NN")
miss <- fun[!vapply(fun, exists, NA, envir = ns, inherits = FALSE)]
say("functions that the scripts call: ", length(fun) - length(miss), " of ", length(fun), " found",
    if (length(miss)) paste0("   MISSING: ", paste(miss, collapse = ", ")) else "")
if (length(miss)) bad <- c(bad, paste("missing functions:", paste(miss, collapse = ", ")))
if (!length(miss)) {
  lay <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "line", k = 2, M = 500)
  set.seed(1)
  s <- DAISIE_A_nn_simulate(c(lac = 2, mu = 0.5, K = 20, gam = 0.01, alpha = 1, disp = 0.5), lay)
  f <- DAISIE_A_nn_features(s$datalist)
  key <- round(unname(f[c("log_species", "frac_I", "col_q50", "ltt10")]), 4)
  say("one simulated archipelago: status ", s$status, ", species ", s$n_species, ", events ", s$n_events, ", ", length(f),
      " summary statistics, four of them ", paste(key, collapse = " "))
  if (!identical(s$status, "ok") || s$n_species != 38 || s$n_events != 63) bad <- c(bad, "the test archipelago is not the expected one (ok, 38 species, 63 events)")
  if (length(f) != 117L || !isTRUE(all.equal(key, c(3.6636, 0.3158, 0.3345, 2.1972)))) {
    bad <- c(bad, "the summary statistics are not the expected ones (117 numbers; 3.6636 0.3158 0.3345 2.1972)")
  }
  set.seed(1)
  s3 <- DAISIE_A_nn_simulate(c(lac = 2, mu = 0.5, K = 20, gam = 0.01, alpha = 1, disp = 0.5), lay, sampling_fraction = 0.5,
                             colonisation_known = 0.5)
  f3 <- DAISIE_A_nn_features(s3$datalist)
  cnt <- unname(round(expm1(f3[c("log_species", "log_missing", "log_I_unknown")])))
  key3 <- round(unname(f3[c("log_missing_ratio", "frac_I_unknown", "col_q50")]), 4)
  say("the same archipelago, incomplete: ", cnt[1], " species in the phylogenies, ", cnt[2], " missing, ", cnt[3],
      " non-endemics with an unknown colonization time; ", paste(key3, collapse = " "))
  if (!identical(cnt, c(24, 14, 4)) || !isTRUE(all.equal(key3, c(0.4595, 0.5, 0.6267)))) {
    bad <- c(bad, "the incomplete sampling is not the expected one (24, 14, 4; 0.4595 0.5 0.6267)")
  }
  set.seed(1)
  s2 <- DAISIE_A_nn_simulate(c(lac = 50, mu = 0.5, K = 500, gam = 0.05, alpha = 1, disp = 0.5), lay, max_species = 50)
  say("species limit: ", s2$status); if (!identical(s2$status, "stopped")) bad <- c(bad, "the limit on the number of species does not work")
  e <- new.env(); sys.source("layout_def.R", e); sys.source("prior_def.R", e)
  say("layout of layout_def.R:"); print(e$layout)
  say("prior of prior_def.R (central 95% intervals):")
  print(data.frame(parameter = e$prior$par, lower = e$prior$lower, upper = e$prior$upper, row.names = NULL), row.names = FALSE)
  say("window: ", e$MIN_SPECIES, " to ", e$MAX_SPECIES, " species, at most ", e$MAX_CLADES, " clades; sampling fraction 1 with probability ",
      e$P_COMPLETE, ", otherwise uniform ", e$F_MIN, " to 1; colonization times known with probability 1 with probability ", e$P_COL_KNOWN,
      ", otherwise uniform ", e$G_MIN, " to 1")
}
if (length(bad)) { say("\nWRONG: ", paste(bad, collapse = "; "), "\nDo not submit anything with this package."); quit(status = 1) }
say("\nOK: the package fits these scripts.")
