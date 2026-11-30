# Merge the pool files of the simulation tasks into the binary files for training, WITHOUT holding all archipelagos in memory.
#   Rscript merge_stream.R <pool folder> <output folder> <number of training tasks>
# Training pools: pool_000.rds ... pool_<ntasks-1>.rds (in this order); the check pool pool_<ntasks>.rds goes last and is the
# held-out check set.
# Writes: X.bin (n x p float32, row-major: the summary statistics, with those of the incomplete sampling), Z.bin (n x 6 float32,
#         z = ln(parameter)), dims.txt ("n p 6 n_train"), meta_train.rds, meta_check.rds (seed, parameters, M, sampling fraction,
#         probability of a known colonization time, species, species in the phylogenies, missing species, clades, clades with an
#         unknown colonization time, largest count, events), sim_summary.rds, prior.rds, layout.rds, data_summary.txt.
suppressMessages(library(DAISIE))
a <- commandArgs(TRUE); pd <- a[1]; out <- a[2]; nt <- as.integer(a[3])
source("layout_def.R"); source("prior_def.R")
fn <- DAISIE:::DAISIE_A_nn_feature_names(layout$n_islands, sampling = TRUE); p <- length(fn)
files <- file.path(pd, sprintf("pool_%03d.rds", 0:nt)); stopifnot(all(file.exists(files)))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cx <- file(file.path(out, "X.bin"), "wb"); cz <- file(file.path(out, "Z.bin"), "wb")
meta <- vector("list", nt + 1); stats <- vector("list", nt + 1); nrows <- integer(nt + 1); zs1 <- rep(0, 6); zs2 <- rep(0, 6); ntot <- 0
for (i in seq_along(files)) {
  res <- readRDS(files[i]); M <- res$M; n <- nrow(M); stopifnot(!anyNA(M))
  if (!isTRUE(DAISIE:::DAISIE_A_nn_same_layout(res$layout, layout))) stop(basename(files[i]), " was simulated for another layout")
  Z <- log(M[, prior_par, drop = FALSE]); X <- M[, fn, drop = FALSE]
  stopifnot(all(is.finite(X)), all(is.finite(Z)), all(M[, "species"] >= MIN_SPECIES & M[, "species"] <= MAX_SPECIES),
            all(M[, "clades"] <= MAX_CLADES))
  writeBin(as.numeric(t(X)), cx, size = 4); writeBin(as.numeric(t(Z)), cz, size = 4)
  meta[[i]] <- M[, setdiff(colnames(M), fn), drop = FALSE]; nrows[i] <- n
  if (i <= nt) { zs1 <- zs1 + colSums(Z); zs2 <- zs2 + colSums(Z^2); ntot <- ntot + n }
  stats[[i]] <- data.frame(file = basename(files[i]), accepted = n, draws = res$draws, too_small = res$nsmall, too_large = res$nlarge,
                           too_many_clades = res$nclades, stopped_species = res$nstop_species, stopped_events = res$nstop_events,
                           seconds = res$secs, seed0 = res$seed0)
  cat(sprintf("%s: %d archipelagos\n", basename(files[i]), n))
}
close(cx); close(cz)
seeds <- unlist(lapply(meta, function(m) m[, "seed"])); if (anyDuplicated(seeds)) stop("duplicate seeds in the pools")
n_train <- sum(nrows[1:nt]); n_all <- sum(nrows)
writeLines(paste(n_all, p, 6, n_train), file.path(out, "dims.txt"))
mt <- do.call(rbind, meta[1:nt]); saveRDS(mt, file.path(out, "meta_train.rds")); saveRDS(meta[[nt + 1]], file.path(out, "meta_check.rds")); rm(meta)
S <- do.call(rbind, stats); saveRDS(list(per_file = S), file.path(out, "sim_summary.rds"))
saveRDS(c(prior, list(min_species = MIN_SPECIES, max_species = MAX_SPECIES, max_clades = MAX_CLADES, max_stop = MAX_STOP, max_events = MAX_EVENTS,
                      p_complete = P_COMPLETE, f_min = F_MIN, p_col_known = P_COL_KNOWN, g_min = G_MIN)), file.path(out, "prior.rds"))
saveRDS(layout, file.path(out, "layout.rds"))
tot <- colSums(S[, c("accepted", "draws", "too_small", "too_large", "too_many_clades", "stopped_species", "stopped_events", "seconds")])
zm <- zs1 / ntot; zsd <- sqrt(zs2 / ntot - zm^2)
txt <- c(sprintf("layout %s: %d training archipelagos + %d check archipelagos (%d rows, %d summary statistics)", layout$name, n_train, nrows[nt + 1], n_all, p),
         sprintf(paste("draws %d, accepted %d (%.1f%%), too small (< %d species) %d, too large (> %d species) %d, too many clades (> %d) %d,",
                       "stopped at %d species alive %d, stopped at %g events %d; simulation time %.1f core-hours"),
                 tot[["draws"]], tot[["accepted"]], 100 * tot[["accepted"]] / tot[["draws"]], MIN_SPECIES, tot[["too_small"]], MAX_SPECIES, tot[["too_large"]],
                 MAX_CLADES, tot[["too_many_clades"]], as.integer(MAX_STOP), tot[["stopped_species"]], MAX_EVENTS, tot[["stopped_events"]],
                 tot[["seconds"]] / 3600),
         paste("parameters:", paste(prior_par, collapse = " ")),
         sprintf("training archipelagos: %.1f%% complete (no missing species, all colonization times known); median share of the species in the phylogenies %.2f",
                 100 * mean(mt[, "missing"] == 0 & mt[, "unknown_col"] == 0), stats::median(mt[, "sampled"] / mt[, "species"])),
         "mean of z = ln(parameter) in the training data:", paste(round(zm, 3), collapse = " "),
         "   (the prior alone would give):", paste(round(prior$meanlog, 3), collapse = " "),
         "sd of z:", paste(round(zsd, 3), collapse = " "), "   (prior alone):", paste(round(prior$sdlog, 3), collapse = " "))
writeLines(txt, file.path(out, "data_summary.txt")); cat(txt, sep = "\n")
