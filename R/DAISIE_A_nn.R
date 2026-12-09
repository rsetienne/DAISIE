# DAISIE_A_NN: neural posterior estimation of the parameters of the
# archipelago model DAISIE_A from one archipelago dataset, ported from BDR_NN
# (package BDR, github.com/rsetienne/BDR). Everything that a user needs is
# base R: the trained network is read from a model file (an .rds made by
# DAISIE_A_nn_build_model() from the files that the Python training script
# models/training/train_mdn.py writes) and evaluated with matrix algebra.
#
# The network: input = the standardized summary statistics of
# DAISIE_A_nn_features(); 4 layers of 256 units with SiLU activation (the
# numbers are read from the model file); output = a mixture of 8 multivariate
# normal distributions on z = ln(theta), theta = (lac, mu, K, gam, alpha,
# disp), rates per archipelago age: for every component a weight (log-softmax
# of 8 numbers), a mean (6), the diagonal (6, softplus + 1e-3) and the strict
# lower triangle (15, row by row) of the Cholesky factor L of the PRECISION
# matrix P = L L^T. An ensemble of members is an equal mixture. One network is
# trained per archipelago layout (DAISIE_A_nn_layout()); the prior is
# lognormal (DAISIE_A_nn_prior()).

# A posterior draw is kept only if every ln(parameter) is within
# DA_nn_prior_box_sd prior standard deviations of the centre of the prior
# (the prior density there is e^-32 = 1e-14 of its maximum) and finite;
# ln(parameter) is never beyond +-DA_nn_z_limit (exp() overflows at 709.8).
# DAISIE_A_NN() warns when more than DA_nn_outside_warn of the draws of the
# network fell outside. A draw with ln(K) less than DA_nn_K_mirror_width below
# the lower edge of K is mirrored in that edge; a draw further below is
# discarded.
DA_nn_prior_box_sd <- 8
DA_nn_z_limit <- 700
DA_nn_outside_warn <- 0.01
DA_nn_K_mirror_width <- 1

# ---- reading the weights written by the Python training script ------------
DAISIE_A_nn_read_member <- function(dir) {
  man <- utils::read.table(file.path(dir, "manifest.txt"),
                           stringsAsFactors = FALSE, fill = TRUE)
  con <- file(file.path(dir, "weights.bin"), "rb")
  on.exit(close(con))
  lay <- man[grepl("^(body|head)", man$V1), ]
  L <- list()
  for (i in seq_len(nrow(lay))) {
    o <- lay$V2[i]
    n <- lay$V3[i]
    W <- matrix(readBin(con, "numeric", o * n, size = 4), o, n, byrow = TRUE)
    b <- readBin(con, "numeric", o, size = 4)
    L[[i]] <- list(W = W, b = b)
  }
  list(layers = L, D = man$V2[man$V1 == "D"], M = man$V2[man$V1 == "M"])
}

DAISIE_A_nn_read_f32 <- function(file) {
  readBin(file, "numeric", file.size(file) / 4, size = 4)
}

# ---- the forward pass (X: n x p matrix of STANDARDIZED features) -----------
DAISIE_A_nn_forward <- function(m, X) {
  H <- X
  nl <- length(m$layers)
  for (i in seq_len(nl - 1)) {
    H <- tcrossprod(H, m$layers[[i]]$W) + rep(m$layers[[i]]$b, each = nrow(H))
    H <- H / (1 + exp(-H))  # SiLU
  }
  O <- tcrossprod(H, m$layers[[nl]]$W) +
    rep(m$layers[[nl]]$b, each = nrow(H))
  D <- m$D
  M <- m$M
  n <- nrow(X)
  lw <- O[, 1:M, drop = FALSE]
  mx <- apply(lw, 1, max)
  lw <- lw - (mx + log(rowSums(exp(lw - mx))))  # log-softmax
  # PyTorch reshape(n, M, k) is row-major (column = m * k + j); R arrays are
  # column-major: build (n, k, M) and swap
  rs <- function(cols, k) aperm(array(O[, cols], c(n, k, M)), c(1, 3, 2))
  sp <- function(x) ifelse(x > 20, x, log1p(exp(x)))
  list(lw = lw,
       mu = rs(M + 1:(M * D), D),
       dg = sp(rs(M + M * D + 1:(M * D), D)) + 1e-3,
       off = rs(M + 2 * M * D + 1:(M * D * (D - 1) / 2), D * (D - 1) / 2))
}

# numpy tril_indices(D, -1)
DAISIE_A_nn_tri <- function(D) {
  list(i = unlist(lapply(2:D, function(i) rep(i, i - 1))),
       j = unlist(lapply(2:D, function(i) seq_len(i - 1))))
}

# log density of the mixture of one member at (x, z): both standardized
DAISIE_A_nn_logp <- function(m, X, Z) {
  p <- DAISIE_A_nn_forward(m, X)
  D <- m$D
  M <- m$M
  n <- nrow(X)
  tri <- DAISIE_A_nn_tri(D)
  lg <- matrix(0, n, M)
  for (k in seq_len(M)) {
    # (L^T r)_j = L_jj r_j + sum_{i > j} L_ij r_i
    r <- Z - p$mu[, k, ]
    y <- r * p$dg[, k, ]
    for (q in seq_along(tri$i)) {
      y[, tri$j[q]] <- y[, tri$j[q]] + p$off[, k, q] * r[, tri$i[q]]
    }
    lg[, k] <- -0.5 * D * log(2 * pi) + rowSums(log(p$dg[, k, ])) -
      0.5 * rowSums(y^2)
  }
  a <- p$lw + lg
  mx <- apply(a, 1, max)
  mx + log(rowSums(exp(a - mx)))
}

# n draws (standardized z) from the equal mixture of the members, for row i of
# the forward-pass results fw (a list with one element per member)
DAISIE_A_nn_sample_i <- function(fw, i, n, D) {
  tri <- DAISIE_A_nn_tri(D)
  nm <- length(fw)
  Zs <- matrix(0, n, D)
  who <- sample.int(nm, n, replace = TRUE)
  pos <- 1L
  for (k in seq_len(nm)) {
    nk <- sum(who == k)
    if (nk == 0) next
    p <- fw[[k]]
    comp <- sample.int(ncol(p$lw), nk, replace = TRUE, prob = exp(p$lw[i, ]))
    out <- matrix(0, nk, D)
    for (c in unique(comp)) {
      id <- which(comp == c)
      L <- diag(p$dg[i, c, ], D)
      L[cbind(tri$i, tri$j)] <- p$off[i, c, ]
      # L^T y = eps
      out[id, ] <- t(p$mu[i, c, ] +
                       backsolve(t(L), matrix(stats::rnorm(D * length(id)), D)))
    }
    Zs[pos:(pos + nk - 1), ] <- out
    pos <- pos + nk
  }
  Zs[sample.int(n), , drop = FALSE]
}

# ---- the model file ---------------------------------------------------------
#' Build the model file of DAISIE_A_NN from the output of the training script
#'
#' @description Not needed by users of \code{\link{DAISIE_A_NN}()}.
#'   \code{dir} holds the standardization files (\code{x_mean.bin},
#'   \code{x_sd.bin}, \code{z_mean.bin}, \code{z_sd.bin}) and the member
#'   folders (\code{member1}, ...) written by \code{train_mdn.py}.
#'
#' @param dir Folder with the output of the training script.
#' @param layout The \code{\link{DAISIE_A_nn_layout}()} of the training data.
#' @param prior The \code{\link{DAISIE_A_nn_prior}()} of the training data.
#' @param ref Matrix of the (raw) features of the training datasets, used for
#'   the warnings about data outside the training range: the
#'   \code{DAISIE_A_nn_feature_names(n, sampling = FALSE)} for a model trained
#'   on complete data, or all features (\code{sampling = TRUE}) for a model
#'   trained with incomplete sampling.
#' @param species Range of the number of species of the training datasets
#'   (two numbers; species in the phylogenies plus missing species):
#'   \code{\link{DAISIE_A_NN}()} refuses data outside it.
#' @param max_clades Largest number of clades (colonizations with extant
#'   species) of the training datasets: \code{\link{DAISIE_A_NN}()} refuses
#'   data with more.
#' @param info List with information on the training run (stored in the
#'   model).
#' @param file Optional file name: the model is saved there (\code{.rds}).
#' @return An object of class \code{DAISIE_A_nn_model}.
#' @keywords internal
DAISIE_A_nn_build_model <- function(dir, layout, prior, ref, species,
                                    max_clades = Inf, info = list(),
                                    file = NULL) {
  members <- list.files(dir, "^member[0-9]+$", full.names = TRUE)
  members <- members[order(as.integer(sub("member", "", basename(members))))]
  if (length(members) == 0) stop("No member folders in ", dir)
  mem <- lapply(members, DAISIE_A_nn_read_member)
  x_mean <- DAISIE_A_nn_read_f32(file.path(dir, "x_mean.bin"))
  x_sd <- DAISIE_A_nn_read_f32(file.path(dir, "x_sd.bin"))
  z_mean <- DAISIE_A_nn_read_f32(file.path(dir, "z_mean.bin"))
  z_sd <- DAISIE_A_nn_read_f32(file.path(dir, "z_sd.bin"))
  n <- layout$n_islands
  sampling <- ncol(ref) == length(DAISIE_A_nn_feature_names(n, TRUE))
  feature_names <- DAISIE_A_nn_feature_names(n, sampling)
  if (ncol(ref) != length(feature_names) || length(x_mean) != ncol(ref) ||
      ncol(mem[[1]]$layers[[1]]$W) != ncol(ref)) {
    stop("The number of features does not match the layout and the network.")
  }
  colnames(ref) <- feature_names
  Xs <- sweep(sweep(ref, 2, x_mean), 2, x_sd, "/")
  ev <- eigen(stats::cov(Xs), symmetric = TRUE)
  keep <- ev$values > 1e-8 * max(ev$values)
  V <- ev$vectors[, keep, drop = FALSE]
  lam <- ev$values[keep]
  d2 <- rowSums((Xs %*% V)^2 %*% diag(1 / lam, length(lam)))
  model <- list(
    version = 1L,
    layout = layout,
    prior = prior,
    species = range(species),
    max_clades = max_clades,
    feature_names = feature_names,
    # the incomplete sampling of the training data (NULL: complete data)
    sampling = if (sampling) {
      list(min_fraction = exp(-max(ref[, "log_missing_ratio"])),
           max_unknown = max(ref[, "frac_I_unknown"]))
    },
    x_mean = x_mean, x_sd = x_sd, z_mean = z_mean, z_sd = z_sd,
    members = mem,
    ref = list(min = apply(ref, 2, min), max = apply(ref, 2, max), V = V,
               lam = lam, thr = unname(stats::quantile(d2, 0.999)),
               n = nrow(ref)),
    info = utils::modifyList(
      list(created = as.character(Sys.time()),
           package_version = as.character(utils::packageVersion("DAISIE"))),
      info)
  )
  class(model) <- "DAISIE_A_nn_model"
  if (!is.null(file)) saveRDS(model, file, compress = "xz")
  model
}

#' @export
print.DAISIE_A_nn_model <- function(x, ...) {
  # x$ref$n is the size of the reference sample for the range warnings (at
  # most 500,000), not the number of training archipelagos
  n_train <- if (!is.null(x$info$n_train)) x$info$n_train else x$ref$n
  cat("DAISIE_A_NN model for the layout '", x$layout$name, "' (",
      length(x$members), " member", if (length(x$members) > 1) "s",
      ", trained on ", format(n_train, big.mark = ",", scientific = FALSE),
      " archipelagos with ", x$species[1], " to ",
      x$species[2], " species",
      if (!is.null(x$max_clades) && is.finite(x$max_clades)) {
        paste0(" and at most ", x$max_clades, " clades")
      },
      if (is.null(x$sampling)) ", complete data" else
        ", with incomplete sampling", ")\n", sep = "")
  print(x$layout)
  invisible(x)
}

DAISIE_A_nn_load_model <- function(model, layout = NULL) {
  if (is.null(model)) {
    if (is.null(layout)) {
      stop("Give the trained model with 'model', or the layout with 'layout' ",
           "(the newest downloaded model of that layout is used).",
           call. = FALSE)
    }
    model <- DAISIE_A_nn_find_model(layout$name)
    if (!nzchar(model)) {
      stop(DAISIE_A_nn_no_model_message(layout$name), call. = FALSE)
    }
  }
  if (is.character(model)) {
    if (!file.exists(model)) stop("Model file not found: ", model)
    model <- readRDS(model)
  }
  if (!inherits(model, "DAISIE_A_nn_model")) {
    stop("'model' is not a DAISIE_A_NN model (see DAISIE_A_nn_build_model()).")
  }
  if (!is.null(layout)) {
    same <- DAISIE_A_nn_same_layout(model$layout, layout, check_M = FALSE)
    if (!isTRUE(same)) {
      stop("The model was trained for another layout (differences: ",
           paste(same, collapse = ", "), ").", call. = FALSE)
    }
  }
  model
}

# n draws of z = ln(theta) (n x 6) for row i of the forward-pass results fw.
#   (1) Draws that are not finite or lie outside the box of
#       +-DA_nn_prior_box_sd prior standard deviations are discarded and
#       replaced by new draws.
#   (2) K is above lower_K = (largest number of species of one mainland
#       species on one island) - 1, because with carrying capacity K an
#       island has at most ceiling(K) species of one mainland species. The
#       mixture cannot have this sharp edge and smooths it, so a draw that is
#       less than DA_nn_K_mirror_width below ln(lower_K) is mirrored in the
#       edge (the method of images, as in BDR_NN); a draw further below is
#       discarded and replaced.
# The share of the first round that was outside the box (not counting the
# draws below the K edge) is the attribute "share_outside". If after
# max_rounds not enough draws are accepted, the rest is filled by repeating
# accepted draws or, if there is none, by moving draws onto the edge.
DAISIE_A_nn_draw_z <- function(model, fw, i, n, lower_K = 0, max_rounds = 10L) {
  D <- length(model$z_mean)
  kK <- match("K", model$prior$par)
  unstd <- function(zs) {
    sweep(sweep(zs, 2, model$z_sd, "*"), 2, model$z_mean, "+")
  }
  pr <- model$prior
  lo <- pr$meanlog - DA_nn_prior_box_sd * pr$sdlog
  hi <- pr$meanlog + DA_nn_prior_box_sd * pr$sdlog
  lo_K <- if (lower_K > 0) log(lower_K) else -Inf
  settle <- function(x) {
    x[!is.finite(x)] <- Inf
    box <- rowSums(x >= rep(lo, each = nrow(x)) &
                     x <= rep(hi, each = nrow(x))) == D
    near <- box & x[, kK] < lo_K & x[, kK] >= lo_K - DA_nn_K_mirror_width
    x[near, kK] <- 2 * lo_K - x[near, kK]
    list(x = x, box = box, ok = box & x[, kK] >= lo_K & x[, kK] <= hi[kK])
  }
  z <- unstd(DAISIE_A_nn_sample_i(fw, i, n, D))
  cl <- settle(z)
  share_outside <- mean(!cl$box)
  keep <- cl$x[cl$ok, , drop = FALSE]
  rounds <- 0L
  while (nrow(keep) < n && rounds < max_rounds) {
    rounds <- rounds + 1L
    need <- n - nrow(keep)
    m <- min(ceiling(1.2 * need / max(mean(cl$ok), 0.01)), 100L * n)
    sx <- settle(unstd(DAISIE_A_nn_sample_i(fw, i, m, D)))
    keep <- rbind(keep, sx$x[sx$ok, , drop = FALSE])
  }
  if (nrow(keep) < n) {
    fill <- n - nrow(keep)
    if (nrow(keep) > 0L) {
      keep <- rbind(keep, keep[sample.int(nrow(keep), fill, replace = TRUE), ,
                               drop = FALSE])
    } else {
      x <- z[sample.int(n, fill, replace = TRUE), , drop = FALSE]
      x[is.nan(x)] <- NA
      x <- pmin(pmax(x, rep(lo, each = fill)), rep(hi, each = fill))
      x[is.na(x)] <- rep(pr$meanlog, each = fill)[is.na(x)]
      x[, kK] <- pmax(x[, kK], lo_K)
      keep <- x
    }
  }
  structure(keep[seq_len(n), , drop = FALSE], share_outside = share_outside)
}

# posterior draws for datasets with raw features F (n x p) and lower edges of
# K: a list with one (n_draws x 6) matrix per dataset, rates per archipelago
# age, with the attribute "share_outside"
DAISIE_A_nn_posterior <- function(model, F, lower_K, n_draws = 1000) {
  F <- matrix(F, ncol = length(model$x_mean))
  Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/")
  fw <- lapply(model$members, function(m) DAISIE_A_nn_forward(m, Xs))
  lapply(seq_len(nrow(F)), function(i) {
    z <- DAISIE_A_nn_draw_z(model, fw, i, n_draws, lower_K = lower_K[i])
    th <- exp(pmin(pmax(z, -DA_nn_z_limit), DA_nn_z_limit))
    colnames(th) <- model$prior$par
    attr(th, "share_outside") <- attr(z, "share_outside")
    th
  })
}

#' Is a summary statistic outside the range of the training data?
#'
#' @description The limits are stored in the model file (\code{ref$min},
#'   \code{ref$max}) in single precision. The features that are logarithms of
#'   counts (\code{\link{DAISIE_A_nn_count_features}()}) are converted back
#'   to whole numbers and compared with the limits converted in the same way;
#'   the other features are compared with an absolute tolerance of
#'   \code{tol}.
#'
#' @param F Matrix of raw features (one row per dataset) or one vector.
#' @param ref The element \code{ref} of the model.
#' @param n_islands Number of islands.
#' @param feature_names The names of the features of the model.
#' @param tol Tolerance for the other features.
#' @return Logical matrix with the feature names as column names, \code{TRUE}
#'   where a feature is outside the range.
#' @keywords internal
DAISIE_A_nn_outside_range <- function(F, ref, n_islands,
                                      feature_names = names(ref$min),
                                      tol = 1e-9) {
  F <- matrix(F, ncol = length(ref$min))
  out <- sweep(F, 2, ref$min - tol, "<") | sweep(F, 2, ref$max + tol, ">")
  nm <- feature_names
  colnames(out) <- nm
  cf <- DAISIE_A_nn_count_features(n_islands, "log_missing" %in% nm)
  for (type in names(cf)) {
    j <- match(cf[[type]], nm)
    inv <- if (type == "log") exp else expm1
    lo <- inv(ref$min[j])
    hi <- inv(ref$max[j])
    # the stored limits can be rounded to whole numbers
    ok <- hi * 2^-24 * abs(ref$max[j]) < 0.25
    j <- j[ok]
    if (!length(j)) next
    cnt <- round(inv(F[, j, drop = FALSE]))
    out[, j] <- sweep(cnt, 2, round(lo[ok]), "<") |
      sweep(cnt, 2, round(hi[ok]), ">")
  }
  out
}

#' Neural posterior estimation of the parameters of DAISIE_A
#'
#' @description Estimates the six rates of the archipelago model DAISIE_A
#'   (\code{lac}, \code{mu}, \code{K}, \code{gam}, \code{alpha} and
#'   \code{disp}, shared by all islands) from one archipelago dataset with a
#'   trained neural network (neural posterior estimation with a mixture
#'   density network, as \code{BDR_NN()} in package BDR). The answer is a
#'   posterior distribution. It takes a fraction of a second: base R code
#'   reads the trained weights from a model file.
#'
#'   A network is trained for one archipelago layout
#'   (\code{\link{DAISIE_A_nn_layout}()}: the number of islands, their
#'   connections and relative ages, which islands the mainland reaches, the
#'   number of divergence steps \code{k}, and the size of the mainland pool),
#'   with the training chain in the folder \code{models/training} of the
#'   DAISIE repository on GitHub. The posterior assumes that the data come
#'   from that layout.
#'
#' @param datalist Archipelago datalist (see
#'   \code{\link{DAISIE_A_sim_to_datalist}()} and
#'   \code{\link{DAISIE_A_phylo_to_clade}()}): \code{datalist[[1]]} has
#'   \code{island_age} (the age of the oldest island, in your time unit),
#'   \code{not_present} (number of mainland species without species on the
#'   archipelago) and \code{n_islands}. Endemic species that are not in the
#'   phylogenies are given per mainland species in the element
#'   \code{missing} (their ranges); a clade that consists of one non-endemic
#'   species can have an unknown colonization time (\code{NA}). Both need a
#'   model trained with incomplete sampling.
#' @param model The trained model: a file (.rds) or a model object. Default:
#'   the newest model of \code{layout} that you downloaded with
#'   \code{\link{DAISIE_A_nn_download_model}()} (looked for in the folder of
#'   the option \code{DAISIE.model_dir}, or else in
#'   \code{tools::R_user_dir("DAISIE", "data")}).
#' @param layout Optional \code{\link{DAISIE_A_nn_layout}()}: checked against
#'   the layout of the model (and used to find the model if \code{model} is
#'   not given).
#' @param n_draws Number of posterior draws.
#' @param level Credible level of the intervals (default 0.95).
#' @param seed Optional seed of the random number generator.
#' @param check Give warnings if the data or the posterior is outside what
#'   the training covers; stop if the number of species, of clades or of
#'   mainland species is outside the training range.
#'
#' @return An object of class \code{DAISIE_A_nn}: a list with \code{summary}
#'   (median, mean and credible interval of every parameter, per archipelago
#'   age and per unit of time), \code{draws} (posterior draws, rates per
#'   archipelago age), \code{features}, \code{warnings}, \code{share_outside}
#'   (see Details), \code{lower_K}, \code{species} (in the phylogenies plus
#'   missing), \code{missing}, \code{unknown_colonisation} (clades of one
#'   non-endemic species with an unknown colonization time), \code{clades}
#'   and other information on the input.
#'
#' @details The rates are estimated per archipelago age (the networks are
#'   trained with an archipelago age of 1) and also given per unit of your
#'   time (divided by \code{island_age}); \code{K} is not changed. The prior
#'   is lognormal (see \code{\link{DAISIE_A_nn_prior}()}); it is in the
#'   element \code{prior} of the result.
#'
#'   A posterior draw is discarded and replaced if the logarithm of a
#'   parameter is more than 8 prior standard deviations from the centre of
#'   the prior or not finite (the prior density there is about 1e-14 of its
#'   maximum); \code{share_outside} is the share of the first draws that were
#'   discarded this way, with a warning above 1\%. \code{K} cannot be at or
#'   below \code{lower_K}, the largest number of species of one mainland
#'   species on one island (the missing species included) minus 1 (an island
#'   has at most
#'   \eqn{\lceil K \rceil} species of one mainland species). A mixture of
#'   normal distributions smooths this edge, so a draw of \code{K} that is
#'   less than a factor of 2.7 below \code{lower_K} is mirrored in it (as in
#'   \code{BDR_NN()}), and a draw further below is replaced.
#'
#'   The trained models are not part of the package. \code{DAISIE_A_NN()}
#'   never downloads by itself.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' \dontrun{
#' layout <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "line",
#'                              k = 2, M = c(1000, 10000))
#' set.seed(1)
#' # an archipelago with 2000 mainland species; 70 percent of the endemic
#' # species in the phylogenies, half of the colonization times of the
#' # non-endemic singletons known
#' s <- DAISIE_A_nn_simulate(c(lac = 2, mu = 0.5, K = 20, gam = 0.01,
#'                             alpha = 1, disp = 0.5), layout, M = 2000,
#'                           sampling_fraction = 0.7, colonisation_known = 0.5)
#' fit <- DAISIE_A_NN(s$datalist, model = "DAISIE_A_NN_n3_line_k2_v1.rds")
#' fit
#' plot(fit)
#' }
DAISIE_A_NN <- function(datalist,
                        model = NULL,
                        layout = NULL,
                        n_draws = 10000,
                        level = 0.95,
                        seed = NULL,
                        check = TRUE) {
  model <- DAISIE_A_nn_load_model(model, layout)
  if (!is.null(seed)) set.seed(seed)
  lay <- model$layout
  info <- datalist[[1]]
  if (!identical(as.integer(info$n_islands), lay$n_islands)) {
    stop("The data have ", info$n_islands, " islands; the model was trained ",
         "for ", lay$n_islands, ".", call. = FALSE)
  }
  f_all <- DAISIE_A_nn_features(datalist)
  S_phylo <- round(expm1(f_all[["log_species"]]))
  n_missing <- round(expm1(f_all[["log_missing"]]))
  n_unknown <- round(expm1(f_all[["log_I_unknown"]]))
  S <- S_phylo + n_missing
  n_clades <- round(expm1(f_all[["log_clades"]]))
  M <- round(exp(f_all[["logM"]]))
  if (is.null(model$sampling) && (n_missing > 0 || n_unknown > 0)) {
    stop("The data have ", n_missing, " missing species and ", n_unknown,
         " non-endemic species with an unknown colonization time, but the ",
         "model was trained on complete data only.", call. = FALSE)
  }
  f <- f_all[model$feature_names]
  wrn <- character(0)
  problems <- character(0)
  if (S < model$species[1] || S > model$species[2]) {
    problems <- c(problems, paste0(
      "the archipelago has ", S, " species; the network was trained for ",
      model$species[1], " to ", model$species[2]))
  }
  if (!is.null(model$max_clades) && n_clades > model$max_clades) {
    problems <- c(problems, paste0(
      "the archipelago has ", n_clades, " clades (colonizations); the ",
      "network was trained for at most ", model$max_clades))
  }
  if (M < min(lay$M) || M > max(lay$M)) {
    problems <- c(problems, paste0(
      "the number of mainland species is ", M, "; the network was trained ",
      "for ", paste(lay$M, collapse = " to ")))
  }
  if (length(problems)) {
    if (check) stop(paste(problems, collapse = "; "), call. = FALSE)
    wrn <- c(wrn, problems)
  }
  island_age <- info$island_age
  if (check && !is.null(model$sampling)) {
    if (S_phylo / S < model$sampling$min_fraction - 1e-9) {
      wrn <- c(wrn, sprintf(paste0(
        "%.0f%% of the species are in the phylogenies, fewer than in any ",
        "training archipelago (%.0f%%)"), 100 * S_phylo / S,
        100 * model$sampling$min_fraction))
    }
    if (f_all[["frac_I_unknown"]] > model$sampling$max_unknown + 1e-9) {
      wrn <- c(wrn, paste0(
        "the share of the non-endemic single-species clades with an unknown ",
        "colonization time is above that of any training archipelago"))
    }
  }
  if (check) {
    out <- which(DAISIE_A_nn_outside_range(f, model$ref, lay$n_islands,
                                           model$feature_names)[1, ])
    if (length(out)) {
      wrn <- c(wrn, paste0(
        "the data are outside the range of the training data for ",
        length(out), " of the ", length(f), " summary statistics (",
        paste(utils::head(names(f)[out], 5), collapse = ", "),
        if (length(out) > 5) ", ...", "): the posterior may be unreliable"))
    }
    xs <- (f - model$x_mean) / model$x_sd
    d2 <- sum((as.numeric(xs %*% model$ref$V))^2 / model$ref$lam)
    if (d2 > model$ref$thr) {
      wrn <- c(wrn, sprintf(paste0(
        "the distance of the data from the training data (Mahalanobis ",
        "squared %.0f) is above the 99.9th percentile of the training data ",
        "(%.0f)"), d2, model$ref$thr))
    }
  }
  lower_K <- max(0, round(exp(f_all[["log_maxcount_all"]])) - 1)
  th <- DAISIE_A_nn_posterior(model, matrix(f, 1), lower_K, n_draws)[[1]]
  so <- attr(th, "share_outside")
  attr(th, "share_outside") <- NULL
  if (check && so > DA_nn_outside_warn) {
    wrn <- c(wrn, sprintf(paste0(
      "%.1f%% of the draws of the neural network lay outside the region that ",
      "the prior can reach (more than %d prior standard deviations from the ",
      "centre of the prior, or not finite); they were replaced by new draws. ",
      "The ensemble is unreliable for these data: do not trust the ",
      "posterior"), 100 * so, as.integer(DA_nn_prior_box_sd)))
  }
  pr <- model$prior
  if (check) {
    u <- stats::pnorm((log(th) - rep(pr$meanlog, each = nrow(th))) /
                        rep(pr$sdlog, each = nrow(th)))
    for (j in seq_len(ncol(th))) {
      lowm <- mean(u[, j] < 0.01)
      highm <- mean(u[, j] > 0.99)
      if (lowm > 0.1) {
        wrn <- c(wrn, sprintf(paste0(
          "more than 10%% of the posterior of %s (%.0f%%) is in the lowest ",
          "1%% of its prior: not determined by the data, or below what the ",
          "prior allows"), pr$par[j], 100 * lowm))
      }
      if (highm > 0.1) {
        wrn <- c(wrn, sprintf(paste0(
          "more than 10%% of the posterior of %s (%.0f%%) is in the highest ",
          "1%% of its prior: not determined by the data, or above what the ",
          "prior allows"), pr$par[j], 100 * highm))
      }
    }
  }
  a <- (1 - level) / 2
  tab <- data.frame(
    parameter = colnames(th),
    median = apply(th, 2, stats::median),
    mean = colMeans(th),
    lower = apply(th, 2, stats::quantile, a, names = FALSE),
    upper = apply(th, 2, stats::quantile, 1 - a, names = FALSE),
    row.names = NULL
  )
  fac <- ifelse(colnames(th) == "K", 1, 1 / island_age)
  tab$median_per_time <- tab$median * fac
  tab$mean_per_time <- tab$mean * fac
  tab$lower_per_time <- tab$lower * fac
  tab$upper_per_time <- tab$upper * fac
  structure(list(summary = tab, draws = th, features = f, warnings = wrn,
                 level = level, island_age = island_age, species = S,
                 missing = n_missing, unknown_colonisation = n_unknown,
                 clades = n_clades, M = M, lower_K = lower_K,
                 share_outside = so, layout = lay, prior = pr,
                 model_info = model$info),
            class = "DAISIE_A_nn")
}

#' @export
print.DAISIE_A_nn <- function(x, digits = 3, ...) {
  cat("DAISIE_A_NN: posterior of the archipelago model (layout '",
      x$layout$name, "', ", x$layout$n_islands, " islands, k = ", x$layout$k,
      ")\n", sep = "")
  cat(x$species, " species",
      if (isTRUE(x$missing > 0)) {
        paste0(" (", x$missing, " not in the phylogenies)")
      },
      ", ", x$clades, " clades",
      if (isTRUE(x$unknown_colonisation > 0)) {
        paste0(" (", x$unknown_colonisation,
               " non-endemic with unknown colonization time)")
      },
      ", ", x$M, " mainland species, archipelago age ",
      signif(x$island_age, 5), "; ", nrow(x$draws), " posterior draws, ",
      100 * x$level, "% credible intervals\n\n", sep = "")
  s <- x$summary
  out <- data.frame(parameter = s$parameter, median = s$median,
                    lower = s$lower, upper = s$upper,
                    `median/T` = s$median_per_time,
                    `lower/T` = s$lower_per_time,
                    `upper/T` = s$upper_per_time, check.names = FALSE)
  out[-1] <- lapply(out[-1], function(v) {
    formatC(signif(v, digits), digits = digits, format = "g")
  })
  print(out, row.names = FALSE, right = TRUE)
  cat("\n", paste(strwrap(paste0(
    "Rates per archipelago age (median, lower, upper) and per unit of your ",
    "own time (columns /T: divided by the archipelago age; K is not ",
    "changed). K is above ", x$lower_K, " (largest number of species of one ",
    "mainland species on one island minus 1)."), width = 78),
    collapse = "\n"), "\n", sep = "")
  if (length(x$warnings)) {
    cat("\nWarnings:\n")
    for (w in x$warnings) cat(" - ", w, "\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.DAISIE_A_nn <- function(object, ...) object$summary

#' Plot the posterior of DAISIE_A_NN
#'
#' @param x A \code{DAISIE_A_nn} object.
#' @param which \code{"marginal"} (default): the posterior density of each
#'   parameter on a logarithmic axis, with the credible interval of
#'   \code{x$level} shaded, the median (solid line) and the prior (dashed
#'   line), in a window around the posterior, and a legend below the panels;
#'   \code{"pairs"}: pairs plot of the posterior draws on logarithmic axes.
#'   The axes are labelled with the values of the parameters (e.g. 0.1, 1,
#'   10), not with their logarithms.
#' @param per_time If \code{TRUE}, the rates are given per unit of your own
#'   time (divided by the archipelago age, \code{K} is not changed), as in
#'   the columns \code{*_per_time} of the summary; default: per archipelago
#'   age, as in \code{x$draws}.
#' @param marks Optional named list of named numeric vectors with values to
#'   mark in each panel of the marginal plot (e.g. the true values of a
#'   simulation or other estimates), on the same scale as the plot (see
#'   \code{per_time}), e.g. \code{list(true = c(lac = 1, mu = 0.3))}.
#'   Parameters missing from a vector are not marked.
#' @param col Colors of the marks.
#' @param labels Optional named list (or character vector) of axis labels for
#'   some or all of the parameters, as character strings or plotmath
#'   expressions, e.g. \code{list(lac = "lac")}. Default: the symbols
#'   \eqn{\lambda^c}{lambda^c} (\code{lac}), \eqn{\mu}{mu} (\code{mu}),
#'   \eqn{K} (\code{K}), \eqn{\gamma}{gamma} (\code{gam}),
#'   \eqn{\alpha}{alpha} (\code{alpha}) and \eqn{\delta}{delta}
#'   (\code{disp}).
#' @param ... Further arguments for plotting.
#' @return \code{x}, invisibly.
#' @family DAISIE_A_NN
#' @export
plot.DAISIE_A_nn <- function(x, which = c("marginal", "pairs"),
                             per_time = FALSE, marks = NULL,
                             col = c("#C0392B", "#2E86C1", "#27AE60",
                                     "#8E44AD"),
                             labels = NULL, ...) {
  which <- match.arg(which)
  draws <- x$draws
  shift <- rep(0, ncol(draws))
  names(shift) <- colnames(draws)
  if (isTRUE(per_time)) {
    rates <- colnames(draws) != "K"
    shift[rates] <- log10(x$island_age)
    draws[, rates] <- draws[, rates] / x$island_age
  }
  lab <- list(lac = quote(lambda^italic(c)), mu = quote(mu),
              K = quote(italic(K)), gam = quote(gamma), alpha = quote(alpha),
              disp = quote(delta))
  for (nm in names(labels)) lab[[nm]] <- labels[[nm]]
  axis_label <- function(pname) {
    l <- lab[[pname]]
    if (is.null(l)) pname else if (is.language(l)) as.expression(l) else l
  }
  if (!is.null(marks)) {
    if (!is.list(marks)) marks <- list(marks)
    if (is.null(names(marks))) names(marks) <- paste("mark", seq_along(marks))
    col <- rep_len(col, length(marks))
  }
  log_axis <- function(side, nint = 4, ...) {
    usr <- graphics::par("usr")[if (side %% 2 == 1) 1:2 else 3:4]
    ticks <- grDevices::axisTicks(usr, log = TRUE, nint = nint)
    tick_labels <- vapply(ticks, function(v) {
      format(signif(v, 6), scientific = FALSE, drop0trailing = TRUE,
             trim = TRUE)
    }, character(1))
    graphics::axis(side, at = log10(ticks), labels = tick_labels, ...)
  }
  d <- log10(draws)
  if (which == "pairs") {
    n <- ncol(d)
    op <- graphics::par(mfrow = c(n, n), mar = rep(0.15, 4),
                        oma = c(3, 3.5, 3, 3.5))
    on.exit(graphics::par(op))
    lims <- apply(d, 2, range)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        graphics::plot.new()
        graphics::plot.window(xlim = lims[, j], ylim = lims[, i])
        graphics::box(col = "grey40")
        if (i == j) {
          graphics::text(mean(lims[, j]), mean(lims[, i]),
                         axis_label(colnames(d)[i]), cex = 1.8)
        } else {
          graphics::points(d[, j], d[, i], pch = 16, cex = 0.3,
                           col = grDevices::adjustcolor("grey30", 0.15), ...)
        }
        if (i == 1 && j %% 2 == 0) log_axis(3, nint = 3, xpd = NA,
                                            cex.axis = 0.8)
        if (i == n && j %% 2 == 1) log_axis(1, nint = 3, xpd = NA,
                                            cex.axis = 0.8)
        if (j == 1 && i %% 2 == 0) log_axis(2, nint = 3, xpd = NA,
                                            cex.axis = 0.8)
        if (j == n && i %% 2 == 1) log_axis(4, nint = 3, xpd = NA,
                                            cex.axis = 0.8)
      }
    }
    return(invisible(x))
  }
  mark_value <- function(m, par) {
    v <- marks[[m]][par]
    if (length(v) == 1 && !is.na(v) && v > 0) log10(unname(v)) else NA
  }
  op <- graphics::par(mfrow = c(2, 3), mar = c(4.2, 3, 1, 1),
                      oma = c(2.5, 0, 0, 0))
  on.exit(graphics::par(op))
  pr <- x$prior
  lev <- if (is.null(x$level)) 0.95 else x$level
  for (j in seq_len(ncol(d))) {
    pname <- colnames(d)[j]
    m <- pr$meanlog[j] / log(10) - shift[j]
    s <- pr$sdlog[j] / log(10)
    xj <- d[, j]
    q <- stats::quantile(xj, c(0.005, 0.995, (1 - lev) / 2, (1 + lev) / 2,
                               0.5), names = FALSE)
    marked <- if (is.null(marks)) numeric(0) else
      vapply(seq_along(marks), mark_value, numeric(1), par = pname)
    rng <- range(q[1:2], marked, na.rm = TRUE)
    rng <- rng + c(-1, 1) * max(0.25 * diff(rng), 0.1)
    dens <- stats::density(xj, n = 512, from = rng[1], to = rng[2])
    prior_y <- stats::dnorm(dens$x, m, s)
    graphics::plot(dens$x, dens$y, type = "n", xlim = rng,
                   ylim = c(0, max(dens$y, prior_y) * 1.08),
                   main = "", xlab = "", ylab = "", xaxt = "n", yaxs = "i",
                   ...)
    log_axis(1)
    graphics::title(xlab = axis_label(pname), line = 2.6, cex.lab = 1.4)
    inside <- dens$x >= q[3] & dens$x <= q[4]
    graphics::polygon(c(dens$x, rev(dens$x)), c(dens$y, rep(0, length(dens$y))),
                      col = "grey88", border = NA)
    graphics::polygon(c(dens$x[inside], rev(dens$x[inside])),
                      c(dens$y[inside], rep(0, sum(inside))),
                      col = "grey70", border = NA)
    graphics::lines(dens$x, dens$y, col = "grey25")
    graphics::segments(q[5], 0, q[5],
                       stats::approx(dens$x, dens$y, q[5])$y, col = "grey15",
                       lwd = 1.5)
    graphics::lines(dens$x, prior_y, lty = 2, col = "grey40")
    for (k in seq_along(marked)) {
      if (!is.na(marked[k])) graphics::abline(v = marked[k], col = col[k],
                                              lwd = 2)
    }
  }
  n_marks <- if (is.null(marks)) 0 else length(marks)
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
                new = TRUE)
  graphics::plot.new()
  graphics::legend("bottom", horiz = TRUE, bty = "n", xpd = NA, cex = 0.9,
                   legend = c(paste0(100 * lev, "% credible interval"),
                              "median", "prior", names(marks)),
                   fill = c("grey70", rep(NA, 2 + n_marks)),
                   border = c("grey70", rep(NA, 2 + n_marks)),
                   lty = c(NA, 1, 2, rep(1, n_marks)),
                   lwd = c(NA, 1.5, 1, rep(2, n_marks)),
                   col = c(NA, "grey15", "grey40", col[seq_len(n_marks)]),
                   x.intersp = 0.6, seg.len = 1.6)
  invisible(x)
}
