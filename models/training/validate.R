# Build the model file and check it on the held-out check archipelagos with the R code that users run (DAISIE_A_NN's own
# functions): accuracy, coverage of the credible intervals, ranks of the true values, held-out loss, by number of species and by
# class of sampling (complete data, and the share of the species in the phylogenies).
# "Relative width of the 90% interval" is the width of the 90% posterior interval divided by the width of the central 95%
# interval of the prior (log10 scale).
#   Rscript validate.R <data folder> <model folder (member0..)> <output prefix> [number of posterior draws]
# Writes <output prefix>_model.rds (the model file), <output prefix>_val.rds (all results), <output prefix>_figures.pdf.
suppressMessages(library(DAISIE))
a <- commandArgs(TRUE); datadir <- a[1]; modeldir <- a[2]; outp <- a[3]; nd <- if (length(a) > 3) as.integer(a[4]) else 1000L
dims <- as.integer(strsplit(readLines(file.path(datadir, "dims.txt")), " ")[[1]]); n_all <- dims[1]; p <- dims[2]; D <- dims[3]; n_train <- dims[4]; nc <- n_all - n_train
read_rows <- function(f, ncol, rows) {
  con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4)
  matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE)
}
layout <- readRDS(file.path(datadir, "layout.rds")); pr <- readRDS(file.path(datadir, "prior.rds"))
prior <- DAISIE_A_nn_prior(lower = pr$lower, upper = pr$upper)
ref <- read_rows(file.path(datadir, "X.bin"), p, 1:min(n_train, 500000))     # reference archipelagos for the warnings of DAISIE_A_NN
chk <- (n_train + 1):n_all; F <- read_rows(file.path(datadir, "X.bin"), p, chk); Zc <- read_rows(file.path(datadir, "Z.bin"), D, chk)
meta <- as.data.frame(readRDS(file.path(datadir, "meta_check.rds"))); stopifnot(nrow(meta) == nc)
model <- DAISIE:::DAISIE_A_nn_build_model(
  modeldir, layout = layout, prior = prior, ref = ref, species = c(pr$min_species, pr$max_species), max_clades = pr$max_clades,
  info = list(n_train = n_train, n_members = length(list.files(modeldir, "^member[0-9]+$")), max_stop = pr$max_stop, max_events = pr$max_events,
              sampling_prior = pr[c("p_complete", "f_min", "p_col_known", "g_min")]),
  file = paste0(outp, "_model.rds"))
pn <- prior$par; truth <- log10(as.matrix(meta[, pn]))
# held-out loss per archipelago: -log q(true z) of the ensemble (equal mixture of the members); q(z) = q'(z') / prod(z_sd)
Xs0 <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); Zs0 <- sweep(sweep(Zc, 2, model$z_mean), 2, model$z_sd, "/")
lps <- sapply(model$members, function(m) DAISIE:::DAISIE_A_nn_logp(m, Xs0, Zs0)); lps <- matrix(lps, nrow = nc)
mx <- apply(lps, 1, max); ens_lp <- mx + log(rowSums(exp(lps - mx))) - log(ncol(lps))
nll <- -ens_lp + sum(log(model$z_sd)); nll_members <- -colMeans(lps) + sum(log(model$z_sd))
# posterior draws with the lower edge of K of every archipelago, as in DAISIE_A_NN()
lower_K <- pmax(0, meta$maxcount - 1)
set.seed(2026); n <- nc; levs <- c(0.5, 0.8, 0.9, 0.95); med <- lo <- hi <- matrix(0, n, D); rk <- matrix(0L, n, D)
cov_in <- array(FALSE, c(n, D, length(levs))); so <- numeric(n)
t0 <- Sys.time(); blocks <- split(seq_len(n), ceiling(seq_len(n) / 2000))
for (b in blocks) {
  dr <- DAISIE:::DAISIE_A_nn_posterior(model, F[b, , drop = FALSE], lower_K[b], nd)
  for (ii in seq_along(b)) {
    i <- b[ii]; L <- log10(dr[[ii]]); med[i, ] <- apply(L, 2, stats::median); so[i] <- attr(dr[[ii]], "share_outside")
    for (j in 1:D) {
      x <- L[, j]; rk[i, j] <- sum(x < truth[i, j])
      for (l in seq_along(levs)) {
        q <- stats::quantile(x, c((1 - levs[l]) / 2, 1 - (1 - levs[l]) / 2), names = FALSE)
        cov_in[i, j, l] <- truth[i, j] >= q[1] & truth[i, j] <= q[2]
        if (levs[l] == 0.9) { lo[i, j] <- q[1]; hi[i, j] <- q[2] }
      }
    }
  }
  cat("posterior draws for", max(b), "of", n, "archipelagos\n")
}
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); width <- hi - lo
prior_w <- matrix(log10(prior$upper / prior$lower), n, D, byrow = TRUE)
S <- meta$species
res <- list(nll = nll, nll_members = nll_members, ntrain = n_train, nd = nd, secs_posterior = secs, n = n, meta = meta, truth = truth,
            med = med, lo90 = lo, hi90 = hi, rank = rk, cov = cov_in, levs = levs, prior_width = prior_w, prior = prior, layout = layout,
            S = S, par = pn, share_outside = so)
tab <- function(idx) {
  data.frame(parameter = pn, n = length(idx),
             MAE_log10 = colMeans(abs(med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])),
             RMSE_log10 = sqrt(colMeans((med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])^2)),
             rel_width90 = colMeans(width[idx, , drop = FALSE] / prior_w[idx, , drop = FALSE]),
             cov50 = colMeans(cov_in[idx, , 1, drop = FALSE]), cov80 = colMeans(cov_in[idx, , 2, drop = FALSE]),
             cov90 = colMeans(cov_in[idx, , 3, drop = FALSE]), cov95 = colMeans(cov_in[idx, , 4, drop = FALSE]), row.names = NULL)
}
res$overall <- tab(seq_len(n)); res$loss <- mean(nll); res$loss_members <- mean(nll_members)
brk <- unique(c(pr$min_species - 1, 10, 30, 100, 300, 1000, pr$max_species)); brk <- brk[brk >= pr$min_species - 1 & brk <= pr$max_species]
tb <- cut(S, brk)
res$by_species <- do.call(rbind, lapply(levels(tb), function(k) if (any(tb == k)) cbind(group = k, tab(which(tb == k)))))
res$loss_by_species <- tapply(nll, tb, mean); res$n_by_species <- table(tb)
# classes of sampling: complete data; otherwise by the share of the species that is in the phylogenies
share <- meta$sampled / meta$species
sc <- ifelse(meta$missing == 0 & meta$unknown_col == 0, "complete",
             as.character(cut(share, c(-Inf, 0.5, 0.8, Inf), labels = c("in phylogenies < 50%", "in phylogenies 50-80%", "in phylogenies > 80%"))))
sc <- factor(sc, levels = c("complete", "in phylogenies > 80%", "in phylogenies 50-80%", "in phylogenies < 50%"))
res$sampling_class <- sc
res$by_sampling <- do.call(rbind, lapply(levels(sc), function(k) if (any(sc == k)) cbind(group = k, tab(which(sc == k)))))
res$loss_by_sampling <- tapply(nll, sc, mean); res$n_by_sampling <- table(sc)
res$rank_hist <- sapply(1:D, function(j) tabulate(pmin(10, floor(rk[, j] / (nd + 1) * 10) + 1), 10)); colnames(res$rank_hist) <- pn
res$rank_chisq <- apply(res$rank_hist, 2, function(h) sum((h - sum(h) / 10)^2 / (sum(h) / 10)))
Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/")
d2 <- rowSums(((Xs %*% model$ref$V)^2) %*% diag(1 / model$ref$lam, length(model$ref$lam)))
res$warn_rate <- c(mahal = mean(d2 > model$ref$thr),
                   outside_range = mean(rowSums(DAISIE:::DAISIE_A_nn_outside_range(F, model$ref, layout$n_islands, model$feature_names)) > 0),
                   share_outside_above_1pct = mean(so > 0.01))
saveRDS(res, paste0(outp, "_val.rds"))
cat("== layout", layout$name, " ntrain", n_train, " check archipelagos", n, " posterior time", round(secs, 1), "s for", n, "x", nd, "draws\n")
print(format(res$overall, digits = 3), row.names = FALSE)
cat("held-out loss -log q(true z): ensemble", round(res$loss, 3), " mean of members", round(res$loss_members, 3), "\n")
cat("by number of species:", paste(names(res$loss_by_species), res$n_by_species, round(res$loss_by_species, 3), collapse = "; "), "\n")
print(format(res$by_species, digits = 3), row.names = FALSE)
cat("by class of sampling:", paste(names(res$loss_by_sampling), res$n_by_sampling, round(res$loss_by_sampling, 3), collapse = "; "), "\n")
print(format(res$by_sampling, digits = 3), row.names = FALSE)
cat("rank chi-square (9 df; 95% limit 16.9):", round(res$rank_chisq, 1), "\nwarning rates:", round(res$warn_rate, 4), "\n")
# figures: posterior median against the truth, and the rank histograms
grDevices::pdf(paste0(outp, "_figures.pdf"), width = 10, height = 7)
op <- graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
for (j in 1:D) {
  graphics::plot(truth[, j], med[, j], pch = ".", col = grDevices::adjustcolor("black", 0.4), xlab = paste0("true log10(", pn[j], ")"),
                 ylab = "posterior median", main = sprintf("%s: MAE %.2f, cov90 %.2f", pn[j], res$overall$MAE_log10[j], res$overall$cov90[j]))
  graphics::abline(0, 1, col = "red")
}
for (j in 1:D) {
  graphics::barplot(res$rank_hist[, j], names.arg = 1:10, main = paste("ranks of the true", pn[j]), xlab = "decile of the posterior")
  graphics::abline(h = n / 10, lty = 2)
}
graphics::par(op); grDevices::dev.off()
