# Importance of the summary statistics for the parameter estimates of DAISIE_A_NN.
#   Rscript importance.R <model .rds> <validation .rds> <output prefix> [archipelagos scored] [cores] [statistics]
# Defaults: 20,000 archipelagos scored, 1 core; [statistics] TRUE also retrains without every single statistic (slow).
# <validation .rds> is the <prefix>_val.rds written by validate.R. Run it from the folder with the scripts: it reads
# layout_def.R and prior_def.R. The environment variable IMPORTANCE_EPOCHS sets the number of training passes of part 2
# (default 60; e.g. 1 for a quick test of the script). With the production check set and 2 cores: about 40 min for the
# simulations (once) and 45 min for the rest; [statistics] TRUE adds about 2 hours.
#
# The data: the check archipelagos of validate.R (100,000 in production), which were never used for training. They are
# regenerated here from the seeds that validate.R stored, with the draw of sim_task.R. Their numbers of species, clades and
# events and their parameters are checked against validate.R's values, and their summary statistics are computed. The result
# is cached in <output prefix>_check.rds, so a second run skips the simulations. The first [archipelagos scored] of them are
# the test set; the others are used to train the networks of part 2.
#
# 1. The trained network (the model file): what its estimates respond to.
#    Gradient sensitivity: the derivative of the posterior mean of ln(parameter) with respect to a statistic, computed by
#    back-propagation through the network. Both are in units of their standard deviation in the training data. The derivative is
#    averaged in absolute value over the test set. A group's sensitivity is the sum over its statistics, also given as a share
#    of the sum over all statistics. This is local: how strongly the estimate follows a small change of a statistic, not how
#    much information the statistic carries.
#
# 2. Retraining: how much information the statistics carry.
#    The same kind of network is trained several times: with all statistics, without one group (or one statistic), and with one
#    group alone. It is a smaller network than the model (3 layers of 128 SiLU units and a normal distribution per parameter
#    instead of a mixture), trained on the other check archipelagos. Each network is scored on the test set by the variance of
#    ln(parameter) that its mean explains (R^2), and by its loss: the mean negative log density of the true value, in nats.
#      unique: the share of the R^2 (or of the information) of the network with all statistics that is lost without the group.
#              This is the information that only this group carries.
#      alone:  the R^2 (or information) of the network with only this group, as a share of that of the network with all
#              statistics. This is all the information that the group carries, including what other groups also carry.
#    The information is the loss under the accepted prior minus the loss of the network. The accepted prior is the
#    distribution of the parameter in the check archipelagos (a kernel density). The network with all statistics is trained
#    with 3 seeds; their spread shows how large a difference must be to be real.
#    Single statistics: the R^2 of a regression of ln(parameter) on the statistic alone (a natural spline with up to 8
#    degrees of freedom, or the mean per value for a statistic with at most 6 values), fitted on the same training set and
#    scored on the test set, as a share of the R^2 of the network with all statistics. With [statistics] TRUE, also the
#    share of R^2 lost when the network is retrained without the statistic (117 more networks).
#    Retraining is used rather than shuffling statistics in the trained network. Shuffling (also shuffling between similar
#    archipelagos) gives combinations of statistics that never occur, and the network then gives estimates far outside the
#    range of the parameters. Shares far above 100% followed in a test, which say nothing about the information in the
#    statistics.
#
# The groups are those of DAISIE_A_nn_features() (see the top of R/DAISIE_A_nn_features.R).
suppressMessages(library(DAISIE))
a <- commandArgs(TRUE)
if (length(a) < 3) stop("Usage: Rscript importance.R <model .rds> <validation .rds> <output prefix> [archipelagos scored] [cores] [statistics]")
model_file <- a[1]; val_file <- a[2]; outp <- a[3]
n_score <- if (length(a) > 3) as.integer(a[4]) else 20000L
cores <- if (length(a) > 4) as.integer(a[5]) else 1L
per_statistic <- if (length(a) > 5) as.logical(a[6]) else FALSE
source("layout_def.R"); source("prior_def.R")
model <- readRDS(model_file); val <- readRDS(val_file)
if (!isTRUE(DAISIE:::DAISIE_A_nn_same_layout(model$layout, layout))) stop("The model was trained for another layout than layout_def.R.")
pn <- model$prior$par; D <- length(pn); fn <- model$feature_names; p <- length(fn); nm <- length(model$members)
n_pool <- nrow(val$meta); n_score <- min(n_score, n_pool %/% 2)
t_start <- Sys.time()
EPOCHS <- as.integer(Sys.getenv("IMPORTANCE_EPOCHS", "60"))
mins <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# ---- the groups of statistics (as at the top of R/DAISIE_A_nn_features.R) --------------------------------------------------
group_of <- function(f) {
  if (f %in% c("log_missing", "log_missing_ratio", "frac_present_missing", "log_I_unknown", "frac_I_unknown",
               "log_maxcount_all") || grepl("^isl[0-9]+_log_missing$", f)) return("incomplete sampling")
  if (f %in% c("logM", "log_present", "frac_present", "log_species", "log_clades", "log_clades_multi")) return("size and pool")
  if (f %in% c("frac_I", "frac_E_single", "frac_E_clade", "frac_clades_mixed", "log_I", "log_E",
               "frac_present_multi_clade")) return("types")
  if (grepl("^range_", f)) return("ranges")
  if (grepl("^isl[0-9]+_", f)) return("islands")
  if (grepl("^pair_", f)) return("pairs of islands")
  if (grepl("^size_", f) || f == "frac_single") return("clade sizes")
  if (grepl("^col_", f)) return("colonization times")
  if (grepl("^crown_", f)) return("crown ages")
  if (grepl("^bt_", f) || f == "log_nodes") return("branching times")
  if (grepl("^ltt", f)) return("lineages through time")
  if (grepl("^term_", f)) return("terminal branches")
  if (grepl("^inter_", f)) return("internal branches")
  if (grepl("^stem_", f)) return("stems")
  if (grepl("^(node|cherry)_", f)) return("ranges in the phylogenies")
  if (grepl("^has_", f)) return("flags")
  if (f == "log_maxcount") return("carrying capacity")
  stop("Statistic ", f, " has no group: add it to group_of() in importance.R")
}
groups <- vapply(fn, group_of, "")
group_names <- unique(groups)
units <- stats::setNames(lapply(group_names, function(g) which(groups == g)), group_names)

# ---- the check archipelagos ---------------------------------------------------------------------------------------------------
draw <- function() {  # as in sim_task.R
  th <- exp(stats::rnorm(6, prior$meanlog, prior$sdlog)); names(th) <- prior_par
  M <- if (length(layout$M) == 1) layout$M else round(exp(stats::runif(1, log(layout$M[1]), log(layout$M[2]))))
  f <- if (stats::runif(1) < P_COMPLETE) 1 else stats::runif(1, F_MIN, 1)
  g <- if (stats::runif(1) < P_COL_KNOWN) 1 else stats::runif(1, G_MIN, 1)
  list(theta = th, M = M, f = f, g = g)
}
one_check <- function(i) {
  set.seed(val$meta$seed[i]); d <- draw()
  s <- DAISIE_A_nn_simulate(d$theta, layout, M = d$M, max_species = MAX_STOP, max_events = MAX_EVENTS,
                            sampling_fraction = d$f, colonisation_known = d$g, species_range = c(MIN_SPECIES, MAX_SPECIES))
  n_clades <- sum(vapply(s$datalist[-1], function(x) length(x$clades), 0L))
  c(d$theta, species = s$n_species, clades = n_clades, events = s$n_events, DAISIE_A_nn_features(s$datalist))
}
cache <- paste0(outp, "_check.rds")
chk <- if (file.exists(cache)) readRDS(cache) else NULL
if (is.null(chk) || nrow(chk) < n_pool) {
  t0 <- Sys.time(); have <- if (is.null(chk)) 0L else nrow(chk)
  rows <- parallel::mclapply((have + 1L):n_pool, one_check, mc.cores = cores)
  bad <- vapply(rows, function(r) inherits(r, "try-error") || is.null(r), TRUE)
  if (any(bad)) stop("The simulation of ", sum(bad), " check archipelagos failed")
  chk <- rbind(chk, do.call(rbind, rows))
  saveRDS(chk, cache)
  cat("regenerated", n_pool - have, "check archipelagos in", mins(t0), "min\n")
}
chk <- chk[seq_len(n_pool), , drop = FALSE]
meta <- val$meta
ok <- all(chk[, "species"] == meta$species) && all(chk[, "clades"] == meta$clades) && all(chk[, "events"] == meta$events) &&
  isTRUE(all.equal(unname(chk[, pn]), unname(as.matrix(meta[, pn])), tolerance = 1e-10))
if (!ok) stop("The regenerated check archipelagos differ from those of validate.R (another version of DAISIE or of the scripts?).")
Xall <- sweep(sweep(chk[, fn, drop = FALSE], 2, model$x_mean), 2, model$x_sd, "/")
Zall <- sweep(sweep(log(chk[, pn, drop = FALSE]), 2, model$z_mean), 2, model$z_sd, "/")
te <- seq_len(n_score)                                                    # test set
rest <- setdiff(seq_len(n_pool), te)
va <- rest[seq_len(length(rest) %/% 10)]; tr <- setdiff(rest, va)           # training and validation sets of part 2
Xs <- Xall[te, , drop = FALSE]; Zs <- Zall[te, , drop = FALSE]
var_z <- stats::setNames(apply(log(chk[te, pn, drop = FALSE]), 2, stats::var), pn)    # ln(theta)
# the loss under the accepted prior (kernel density of all check archipelagos of validate.R), per parameter, ln(theta)
z_prior <- sweep(sweep(log(10) * val$truth[, pn], 2, model$z_mean), 2, model$z_sd, "/")
prior_loss <- stats::setNames(sapply(1:D, function(j) {
  d <- stats::density(z_prior[, j], n = 4096, from = min(z_prior[, j]) - 1, to = max(z_prior[, j]) + 1)
  -mean(log(stats::approx(d$x, d$y, Zs[, j], rule = 2)$y)) + log(model$z_sd[j])
}), pn)
lse <- function(A) { mx <- apply(A, 1, max); mx + log(rowSums(exp(A - mx))) }   # row-wise log-sum-exp

# ---- 1. the trained network ---------------------------------------------------------------------------------------------------
tri <- DAISIE:::DAISIE_A_nn_tri(D)
# marginal variances of the mixture components: Sigma = P^-1 = (L L^T)^-1 = B^T B with B = L^-1 (lower triangular)
marg_var <- function(fw) {
  M <- dim(fw$mu)[2]; nr <- nrow(fw$lw); v <- array(0, c(nr, M, D))
  for (c in seq_len(M)) {
    L <- array(0, c(nr, D, D))
    for (j in 1:D) L[, j, j] <- fw$dg[, c, j]
    for (q in seq_along(tri$i)) L[, tri$i[q], tri$j[q]] <- fw$off[, c, q]
    B <- array(0, dim(L))
    for (j in 1:D) {
      B[, j, j] <- 1 / L[, j, j]
      if (j < D) for (i in (j + 1):D) {
        s <- 0
        for (k in j:(i - 1)) s <- s + L[, i, k] * B[, k, j]
        B[, i, j] <- -s / L[, i, i]
      }
    }
    for (j in 1:D) v[, c, j] <- rowSums(matrix(B[, j:D, j], nr)^2)
  }
  v
}
# per archipelago: log q(z | x) of the ensemble, jointly and per parameter (marginal), and the posterior mean (standardized z)
scores <- function(X) {
  nr <- nrow(X); lj <- matrix(0, nr, nm); lm <- array(0, c(nr, D, nm)); pmean <- matrix(0, nr, D)
  for (k in seq_len(nm)) {
    fw <- DAISIE:::DAISIE_A_nn_forward(model$members[[k]], X)
    M <- ncol(fw$lw); lg <- matrix(0, nr, M)
    for (c in seq_len(M)) {
      r <- Zs - fw$mu[, c, ]; y <- r * fw$dg[, c, ]
      for (q in seq_along(tri$i)) y[, tri$j[q]] <- y[, tri$j[q]] + fw$off[, c, q] * r[, tri$i[q]]
      lg[, c] <- -0.5 * D * log(2 * pi) + rowSums(log(fw$dg[, c, ])) - 0.5 * rowSums(y^2)
    }
    lj[, k] <- lse(fw$lw + lg)
    v <- marg_var(fw); w <- exp(fw$lw)
    for (j in 1:D) {
      lm[, j, k] <- lse(fw$lw + matrix(stats::dnorm(Zs[, j], fw$mu[, , j], sqrt(v[, , j]), log = TRUE), nr))
      pmean[, j] <- pmean[, j] + rowSums(w * fw$mu[, , j]) / nm
    }
  }
  list(joint = lse(lj) - log(nm), marg = sapply(1:D, function(j) lse(matrix(lm[, j, ], nr)) - log(nm)), mean = pmean)
}
sc <- scores(Xs)
nll_check <- max(abs(-sc$joint + sum(log(model$z_sd)) - val$nll[te]))
cat("check: largest difference from the held-out loss of validate.R per archipelago:", signif(nll_check, 3),
    "(the training data are single precision)\n")
model_loss <- stats::setNames(-colMeans(sc$marg) + log(model$z_sd), pn)
model_r2 <- stats::setNames(1 - colMeans(sweep(sc$mean - Zs, 2, model$z_sd, "*")^2) / var_z, pn)
model_info <- prior_loss - model_loss

# gradient sensitivity: d E[z_j | x] / d x for one member, by back-propagation (SiLU' = s (1 + a (1 - s)), s = sigmoid(a))
grad_member <- function(m, Xin) {
  nl <- length(m$layers); H <- Xin; A <- vector("list", nl - 1)
  for (i in seq_len(nl - 1)) {
    A[[i]] <- tcrossprod(H, m$layers[[i]]$W) + rep(m$layers[[i]]$b, each = nrow(H))
    H <- A[[i]] / (1 + exp(-A[[i]]))
  }
  O <- tcrossprod(H, m$layers[[nl]]$W) + rep(m$layers[[nl]]$b, each = nrow(H))
  M <- m$M; lw <- O[, 1:M, drop = FALSE]; w <- exp(lw - lse(lw))
  G <- array(0, c(nrow(Xin), ncol(Xin), D))
  for (j in 1:D) {
    cols <- M + (seq_len(M) - 1) * D + j            # mu[, c, j] (PyTorch row-major reshape, see DAISIE_A_nn_forward())
    mu <- O[, cols, drop = FALSE]
    dO <- matrix(0, nrow(Xin), ncol(O))
    dO[, 1:M] <- w * (mu - rowSums(w * mu)); dO[, cols] <- w
    dH <- dO %*% m$layers[[nl]]$W
    for (i in rev(seq_len(nl - 1))) {
      s <- 1 / (1 + exp(-A[[i]]))
      dH <- (dH * (s * (1 + A[[i]] * (1 - s)))) %*% m$layers[[i]]$W
    }
    G[, , j] <- dH
  }
  G
}
f_chk <- c(1, 4, 60, p); hh <- 1e-4                                       # check against finite differences
g1 <- grad_member(model$members[[1]], Xs[1:5, , drop = FALSE])
pm1 <- function(X) { fw <- DAISIE:::DAISIE_A_nn_forward(model$members[[1]], X); sapply(1:D, function(j) rowSums(exp(fw$lw) * fw$mu[, , j])) }
fd <- sapply(f_chk, function(f) {
  Xa <- Xs[1:5, , drop = FALSE]; Xb <- Xa; Xa[, f] <- Xa[, f] + hh; Xb[, f] <- Xb[, f] - hh
  (pm1(Xa) - pm1(Xb)) / (2 * hh)
})
grad_check <- max(abs(fd - sapply(f_chk, function(f) g1[, f, ])))
cat("check: largest difference between back-propagation and finite differences:", signif(grad_check, 3), "\n")
t0 <- Sys.time()
sens <- matrix(0, p, D, dimnames = list(fn, pn))
for (b in split(te, ceiling(te / 5000))) {
  Xb <- Xs[b, , drop = FALSE]
  sens <- sens + apply(abs(Reduce(`+`, lapply(model$members, function(m) grad_member(m, Xb))) / nm), c(2, 3), sum)
}
sens <- sens / n_score
cat("gradient sensitivity:", mins(t0), "min\n")

# ---- 2. retraining ----------------------------------------------------------------------------------------------------------
# A network of 'depth' layers of 'width' SiLU units with a normal distribution per parameter (mean, log sd), trained by Adam on
# the negative log density, with a learning rate that falls linearly to 0 and early stopping on the validation set.
train_net <- function(cols, seed, width = 128L, depth = 3L, epochs = EPOCHS, patience = 8L, bs = 512L, lr = 1e-3) {
  set.seed(seed)
  Xt <- Xall[tr, cols, drop = FALSE]; Zt <- Zall[tr, , drop = FALSE]
  Xv <- Xall[va, cols, drop = FALSE]; Zv <- Zall[va, , drop = FALSE]
  sz <- c(length(cols), rep(width, depth), 2 * D); nl <- depth + 1
  W <- lapply(seq_len(nl), function(l) matrix(stats::runif(sz[l + 1] * sz[l], -1, 1) * sqrt(6 / (sz[l] + sz[l + 1])), sz[l + 1], sz[l]))
  b <- lapply(seq_len(nl), function(l) numeric(sz[l + 1]))
  mW <- lapply(W, `*`, 0); vW <- mW; mb <- lapply(b, `*`, 0); vb <- mb; it <- 0
  fwd <- function(X, W, b) {
    H <- list(X); A <- list()
    for (l in seq_len(depth)) {
      A[[l]] <- tcrossprod(H[[l]], W[[l]]) + rep(b[[l]], each = nrow(X)); H[[l + 1]] <- A[[l]] / (1 + exp(-A[[l]]))
    }
    list(H = H, A = A, O = tcrossprod(H[[nl]], W[[nl]]) + rep(b[[nl]], each = nrow(X)))
  }
  loss <- function(O, Z) {                                                  # per parameter, standardized z
    ls <- pmin(pmax(O[, D + 1:D, drop = FALSE], -7), 7)
    colMeans(ls + 0.5 * (Z - O[, 1:D, drop = FALSE])^2 * exp(-2 * ls)) + 0.5 * log(2 * pi)
  }
  best <- Inf; bestW <- W; bestb <- b; bad <- 0L; ep_done <- 0L
  for (ep in seq_len(epochs)) {
    lr_ep <- lr * (1 - (ep - 1) / epochs)
    for (s in split(sample.int(nrow(Xt)), ceiling(seq_len(nrow(Xt)) / bs))) {
      f <- fwd(Xt[s, , drop = FALSE], W, b); O <- f$O; Z <- Zt[s, , drop = FALSE]
      lsr <- O[, D + 1:D, drop = FALSE]; ls <- pmin(pmax(lsr, -7), 7); iv <- exp(-2 * ls); r <- Z - O[, 1:D, drop = FALSE]
      dH <- cbind(-r * iv, (1 - r^2 * iv) * (lsr > -7 & lsr < 7)) / length(s)
      gW <- vector("list", nl); gb <- gW
      for (l in rev(seq_len(nl))) {
        if (l < nl) { sg <- 1 / (1 + exp(-f$A[[l]])); dH <- dH * (sg * (1 + f$A[[l]] * (1 - sg))) }
        gW[[l]] <- crossprod(dH, f$H[[l]]); gb[[l]] <- colSums(dH)
        if (l > 1) dH <- dH %*% W[[l]]
      }
      it <- it + 1; c1 <- 1 - 0.9^it; c2 <- 1 - 0.999^it
      for (l in seq_len(nl)) {
        mW[[l]] <- 0.9 * mW[[l]] + 0.1 * gW[[l]]; vW[[l]] <- 0.999 * vW[[l]] + 0.001 * gW[[l]]^2
        W[[l]] <- W[[l]] - lr_ep * (mW[[l]] / c1) / (sqrt(vW[[l]] / c2) + 1e-8)
        mb[[l]] <- 0.9 * mb[[l]] + 0.1 * gb[[l]]; vb[[l]] <- 0.999 * vb[[l]] + 0.001 * gb[[l]]^2
        b[[l]] <- b[[l]] - lr_ep * (mb[[l]] / c1) / (sqrt(vb[[l]] / c2) + 1e-8)
      }
    }
    ep_done <- ep
    vl <- sum(loss(fwd(Xv, W, b)$O, Zv))
    if (is.finite(vl) && vl < best - 1e-4) { best <- vl; bestW <- W; bestb <- b; bad <- 0L } else {
      bad <- bad + 1L; if (bad >= patience) break
    }
  }
  O <- fwd(Xs[, cols, drop = FALSE], bestW, bestb)$O                         # score on the test set (ln theta)
  list(loss = stats::setNames(loss(O, Zs) + log(model$z_sd), pn),
       r2 = stats::setNames(1 - colMeans(sweep(O[, 1:D, drop = FALSE] - Zs, 2, model$z_sd, "*")^2) / var_z, pn),
       epochs = ep_done)
}
runs <- c(lapply(1:3, function(s) list(name = "all statistics", kind = "all", cols = seq_len(p), seed = s)),
          lapply(group_names, function(g) list(name = g, kind = "without group", cols = setdiff(seq_len(p), units[[g]]), seed = 1)),
          lapply(group_names, function(g) list(name = g, kind = "group alone", cols = units[[g]], seed = 1)),
          if (per_statistic) lapply(seq_len(p), function(f) list(name = fn[f], kind = "without statistic", cols = setdiff(seq_len(p), f), seed = 1)))
t0 <- Sys.time()
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
fits <- parallel::mclapply(runs, function(r) train_net(r$cols, r$seed), mc.cores = cores, mc.preschedule = FALSE)
cat("retraining:", length(runs), "networks in", mins(t0), "min\n")
kinds <- vapply(runs, `[[`, "", "kind"); names_r <- vapply(runs, `[[`, "", "name")
R2 <- t(vapply(fits, `[[`, numeric(D), "r2")); LO <- t(vapply(fits, `[[`, numeric(D), "loss"))
full <- kinds == "all"
r2_full <- colMeans(R2[full, , drop = FALSE]); r2_sd <- apply(R2[full, , drop = FALSE], 2, stats::sd)
info_full <- prior_loss - colMeans(LO[full, , drop = FALSE]); info_sd <- apply(LO[full, , drop = FALSE], 2, stats::sd)
pick <- function(kind, nm_) which(kinds == kind & names_r == nm_)

# single statistics alone: spline regression (or the mean per value), fitted on the training set, R^2 on the test set
t0 <- Sys.time()
lnth <- log(chk[, pn, drop = FALSE])
stat_alone <- t(vapply(fn, function(f) {
  xt <- chk[tr, f]; xs <- chk[te, f]; u <- length(unique(xt))
  vapply(pn, function(j) {
    yt <- lnth[tr, j]; ys <- lnth[te, j]
    if (u < 2) return(0)
    pred <- if (u <= 6) {
      m <- tapply(yt, factor(xt), mean); pr <- m[as.character(xs)]; pr[is.na(pr)] <- mean(yt); pr
    } else {
      fit <- stats::lm(y ~ splines::ns(x, df = min(8L, u - 1L)), data = data.frame(x = xt, y = yt))
      stats::predict(fit, newdata = data.frame(x = xs))
    }
    1 - mean((ys - pred)^2) / stats::var(ys)
  }, 0)
}, numeric(D)))
cat("single statistics alone:", mins(t0), "min\n")

# ---- tables, figure -------------------------------------------------------------------------------------------------------
tab_g <- do.call(rbind, lapply(group_names, function(g) {
  w <- pick("without group", g); al <- pick("group alone", g)
  cbind(data.frame(group = g, statistics = length(units[[g]])),
        t(stats::setNames(100 * (r2_full - R2[w, ]) / r2_full, paste0("unique_", pn))),
        t(stats::setNames(100 * R2[al, ] / r2_full, paste0("alone_", pn))),
        t(stats::setNames(100 * colSums(sens[units[[g]], , drop = FALSE]) / colSums(sens), paste0("grad_", pn))),
        t(stats::setNames(100 * (LO[w, ] - (prior_loss - info_full)) / info_full, paste0("unique_info_", pn))),
        t(stats::setNames(100 * (prior_loss - LO[al, ]) / info_full, paste0("alone_info_", pn))))
}))
tab_f <- data.frame(statistic = fn, group = groups, t(t(100 * sens) / colSums(sens)), t(t(100 * stat_alone) / r2_full),
                    check.names = FALSE)
names(tab_f)[2 + seq_len(2 * D)] <- c(paste0("grad_", pn), paste0("alone_", pn))
if (per_statistic) {
  U <- t(sapply(fn, function(f) 100 * (r2_full - R2[pick("without statistic", f), ]) / r2_full)); colnames(U) <- paste0("unique_", pn)
  tab_f <- cbind(tab_f, U)
}
res <- list(n_test = n_score, n_train = length(tr), n_validation = length(va), prior_loss = prior_loss, var = var_z,
            model = list(r2 = model_r2, loss = model_loss, info = model_info), sensitivity = sens,
            retrain = list(runs = data.frame(kind = kinds, name = names_r, epochs = vapply(fits, `[[`, 0L, "epochs")),
                           r2 = R2, loss = LO, r2_full = r2_full, r2_sd = r2_sd, info_full = info_full, info_sd = info_sd),
            groups = tab_g, statistics = tab_f, nll_check = nll_check, grad_check = grad_check, model_info = model$info,
            layout = layout$name, minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
saveRDS(res, paste0(outp, "_importance.rds"))
utils::write.csv(tab_g, paste0(outp, "_importance_groups.csv"), row.names = FALSE)
utils::write.csv(tab_f, paste0(outp, "_importance_statistics.csv"), row.names = FALSE)

heat <- function(Mx, main, zmax, fmt) {
  op <- graphics::par(mar = c(1, 13, 4, 1)); on.exit(graphics::par(op))
  cols <- grDevices::hcl.colors(60, "YlOrRd", rev = TRUE)
  Mr <- Mx[nrow(Mx):1, , drop = FALSE]
  graphics::image(seq_len(ncol(Mr)), seq_len(nrow(Mr)), t(pmin(pmax(Mr, 0), zmax)), col = cols, zlim = c(0, zmax), axes = FALSE,
                  xlab = "", ylab = "", main = main, cex.main = 0.95)
  graphics::axis(3, seq_len(ncol(Mr)), colnames(Mr), tick = FALSE, line = -0.6)
  graphics::axis(2, seq_len(nrow(Mr)), rownames(Mr), las = 1, tick = FALSE)
  graphics::text(rep(seq_len(ncol(Mr)), each = nrow(Mr)), rep(seq_len(nrow(Mr)), ncol(Mr)), sprintf(fmt, Mr), cex = 0.75)
}
mk <- function(prefix) { Mx <- as.matrix(tab_g[, paste0(prefix, pn)]); dimnames(Mx) <- list(tab_g$group, pn); Mx }
ord <- order(rowSums(mk("alone_")), decreasing = TRUE)
plot_all <- function() {
  heat(mk("unique_")[ord, ], "Unique: R^2 lost without the group (% of the R^2 with all statistics)", 20, "%.1f")
  heat(mk("alone_")[ord, ], "Alone: R^2 with the group alone (% of the R^2 with all statistics)", 100, "%.0f")
  heat(mk("grad_")[ord, ], "Trained network: share of the gradient sensitivity of the posterior mean (%)", 30, "%.0f")
}
grDevices::pdf(paste0(outp, "_importance.pdf"), width = 9, height = 7); plot_all(); grDevices::dev.off()
grDevices::png(paste0(outp, "_importance_%d.png"), width = 9, height = 7, units = "in", res = 110); plot_all(); grDevices::dev.off()

cat("\n== importance of the summary statistics: layout", layout$name, "; test set", n_score, "archipelagos, retraining on",
    length(tr), "(+", length(va), "for early stopping)\n")
cat("R^2 of ln(parameter): trained network", paste(pn, sprintf("%.3f", model_r2), collapse = ", "), "\n")
cat("                      retrained, all statistics", paste(pn, sprintf("%.3f", r2_full), collapse = ", "),
    "\n                      (sd over 3 seeds", paste(sprintf("%.3f", r2_sd), collapse = ", "), ")\n")
cat("information (nats): trained network", paste(pn, sprintf("%.2f", model_info), collapse = ", "),
    "\n                    retrained, all statistics", paste(pn, sprintf("%.2f", info_full), collapse = ", "), "\n\n")
show <- function(prefix, title) {
  cat(title, "\n")
  print(data.frame(group = tab_g$group[ord], n = tab_g$statistics[ord], round(tab_g[ord, paste0(prefix, pn)], 1),
                   check.names = FALSE), row.names = FALSE)
  cat("\n")
}
show("unique_", "UNIQUE: R^2 lost when the network is retrained without the group (% of the R^2 with all statistics)")
show("alone_", "ALONE: R^2 of a network trained on the group alone (% of the R^2 with all statistics)")
show("grad_", "TRAINED NETWORK: share of the gradient sensitivity of the posterior mean (%)")
cat("STATISTICS: the 8 with the most information alone, per parameter (R^2 of a spline regression, % of the R^2 with all statistics)\n")
for (j in pn) {
  o <- order(-tab_f[[paste0("alone_", j)]])[1:8]
  cat(sprintf("%-6s", j), paste0(tab_f$statistic[o], " ", sprintf("%.0f", tab_f[[paste0("alone_", j)]][o]), collapse = ", "), "\n")
}
cat("\nSTATISTICS: the 8 with the largest gradient sensitivity in the trained network, per parameter (% of the sum)\n")
for (j in pn) {
  o <- order(-tab_f[[paste0("grad_", j)]])[1:8]
  cat(sprintf("%-6s", j), paste0(tab_f$statistic[o], " ", sprintf("%.1f", tab_f[[paste0("grad_", j)]][o]), collapse = ", "), "\n")
}
if (per_statistic) {
  cat("\nSTATISTICS: the 8 with the most R^2 lost when retrained without them, per parameter (%)\n")
  for (j in pn) {
    o <- order(-tab_f[[paste0("unique_", j)]])[1:8]
    cat(sprintf("%-6s", j), paste0(tab_f$statistic[o], " ", sprintf("%.1f", tab_f[[paste0("unique_", j)]][o]), collapse = ", "), "\n")
  }
}
cat("\nfinished in", round(res$minutes, 1), "min\n")
