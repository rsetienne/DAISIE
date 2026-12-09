# DAISIE_A_NN: layouts and prior, the fast simulation for the training (also
# with incomplete sampling), the summary statistics, the base-R forward pass
# against PyTorch, the sampler, the whole function with tiny toy models and
# the download of models. The toy models (2 members of 4 layers of 16 units,
# trained for 3 passes on 200 archipelagos of a trial run of models/training
# for the layout n3_line_k2) are useless as estimators but exercise every
# step: tests/testthat/nn_toy was trained on complete data (108 inputs),
# tests/testthat/nn_toy_sampling with incomplete sampling (117 inputs).

toy_layout <- function() {
  DAISIE_A_nn_layout(n_islands = 3, connectivity = "line", k = 2, M = 1000,
                     name = "n3_line_k2")
}

toy_sim <- function(seed, theta = c(lac = 2, mu = 0.5, K = 20, gam = 0.005,
                                    alpha = 1, disp = 0.5),
                    sampling_fraction = 1, colonisation_known = 1) {
  set.seed(seed)
  for (i in 1:50) {
    s <- DAISIE_A_nn_simulate(theta, toy_layout(),
                              sampling_fraction = sampling_fraction,
                              colonisation_known = colonisation_known)
    if (s$status == "ok" && s$n_species >= 5) return(s$datalist)
  }
  stop("no archipelago")
}

# hand-made archipelago of age 2 with two islands; the expected statistics
# are worked out by hand in the test below
hand_datalist <- function() {
  nd <- function(node, parent, age, range = NA, type = NA) {
    data.frame(node = node, parent = parent, age = age, range = range,
               type = type, species = NA, stringsAsFactors = FALSE)
  }
  list(
    list(island_age = 2, not_present = 7L, n_islands = 2L),
    list(clades = list(
      list(colonisation_time = 1.6,
           nodes = nd(1:5, c(0, 1, 1, 3, 3), c(1, 0, 0.4, 0, 0),
                      c(NA, "10", NA, "11", "01"), c(NA, "E", NA, "I", "E"))),
      list(colonisation_time = 0.5, nodes = nd(1, 0, 0, "01", "E"))),
      nonendemic_range = NA, missing = character(0)),
    list(clades = list(
      list(colonisation_time = 1.2, nodes = nd(1, 0, 0, "11", "I"))),
      nonendemic_range = NA, missing = character(0)))
}

# the same archipelago with two endemic species of the first mainland species
# missing (one on island 1, one on both islands) and an unknown colonization
# time of the non-endemic singleton of the second
hand_datalist_incomplete <- function() {
  dl <- hand_datalist()
  dl[[2]]$missing <- c("10", "11")
  dl[[3]]$clades[[1]]$colonisation_time <- NA
  dl
}

base_names <- function(n) DAISIE_A_nn_feature_names(n, sampling = FALSE)

test_that("layouts are checked and compared", {
  lay <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "line",
                            mainland = c(1, 0, 1), island_ages = c(4, 2, 1),
                            k = 2, M = c(500, 2000))
  expect_s3_class(lay, "DAISIE_A_nn_layout")
  expect_identical(lay$name, "n3_line_k2")
  expect_equal(lay$island_ages, c(1, 0.5, 0.25))
  expect_equal(lay$M, c(500, 2000))
  expect_equal(lay$connectivity, DAISIE_A_connectivity(3, "line"))
  expect_output(print(lay), "relative island ages")
  expect_true(DAISIE_A_nn_same_layout(lay, lay))
  lay2 <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "full",
                             mainland = c(1, 0, 1), island_ages = c(4, 2, 1),
                             k = 2, M = 1000)
  expect_identical(DAISIE_A_nn_same_layout(lay, lay2),
                   c("connectivity", "M"))
  expect_true(DAISIE_A_nn_same_layout(lay, lay2, check_M = FALSE) !=
                TRUE)
  # all islands as old as the archipelago: no island ages
  expect_null(DAISIE_A_nn_layout(2, island_ages = c(3, 3))$island_ages)
  expect_error(DAISIE_A_nn_layout(2, mainland = c(0, 0)), "mainland")
  expect_error(DAISIE_A_nn_layout(2, M = 0), "M")
  expect_error(DAISIE_A_nn_layout(31), "n_islands")
  expect_error(DAISIE_A_nn_layout(2, name = "a b"), "name")
  expect_error(DAISIE_A_nn_layout(2, k = 0), "k")
})

test_that("the prior is lognormal with the given central 95% intervals", {
  pr <- DAISIE_A_nn_prior()
  expect_identical(pr$par, c("lac", "mu", "K", "gam", "alpha", "disp"))
  expect_equal(unname(stats::qlnorm(0.025, pr$meanlog, pr$sdlog)),
               unname(pr$lower), tolerance = 1e-3)
  expect_equal(unname(stats::qlnorm(0.975, pr$meanlog, pr$sdlog)),
               unname(pr$upper), tolerance = 1e-3)
  pr2 <- DAISIE_A_nn_prior(lower = c(K = 5), upper = c(K = 500))
  expect_equal(unname(pr2$lower["K"]), 5)
  expect_equal(pr2$meanlog[-3], pr$meanlog[-3])
  expect_error(DAISIE_A_nn_prior(lower = c(foo = 1)), "named")
  expect_error(DAISIE_A_nn_prior(lower = c(K = 2000)), "lower < upper")
})

test_that("the fast simulation equals DAISIE_A_sim() and its datalist", {
  theta <- c(lac = 3, mu = 0.6, K = 15, gam = 0.03, alpha = 1.5, disp = 0.8)
  layouts <- list(
    DAISIE_A_nn_layout(3, "line", mainland = c(1, 0, 1), k = 2, M = 100),
    DAISIE_A_nn_layout(4, "full", island_ages = c(4, 3, 2, 1), k = 1,
                       clado_single = "split", M = 60),
    DAISIE_A_nn_layout(3, "ring", island_ages = c(1, 1, 0.6),
                       submergence_ages = c(NA, 0.3, NA), k = 3, M = 60)
  )
  for (lay in layouts) {
    pars <- DAISIE_A_nn_pars(theta, lay)
    for (seed in 1:3) {
      set.seed(seed)
      rep <- DAISIE_A_sim(time = 1, M = lay$M, pars = pars, replicates = 1,
                          sample_freq = Inf, verbose = FALSE,
                          sampler = "tree")[[1]]
      dl <- DAISIE_A_sim_to_datalist(rep)
      dl[[1]] <- dl[[1]][c("island_age", "not_present", "n_islands")]
      set.seed(seed)
      s <- DAISIE_A_nn_simulate(theta, lay)
      expect_identical(s$datalist, dl)
      expect_identical(s$status, "ok")
      n_tips <- sum(vapply(dl[-1], function(x) {
        sum(vapply(x$clades, function(cl) sum(!is.na(cl$nodes$range)), 0))
      }, 0))
      expect_identical(s$n_species, n_tips)
      # incomplete sampling as DAISIE_A_sim_to_datalist()
      set.seed(seed)
      rep <- DAISIE_A_sim(time = 1, M = lay$M, pars = pars, replicates = 1,
                          sample_freq = Inf, verbose = FALSE,
                          sampler = "tree")[[1]]
      dl <- DAISIE_A_sim_to_datalist(rep, prop_missing = 1 - 0.6,
                                     prop_unknown_colonisation = 1 - 0.3)
      dl[[1]] <- dl[[1]][c("island_age", "not_present", "n_islands")]
      set.seed(seed)
      s <- DAISIE_A_nn_simulate(theta, lay, sampling_fraction = 0.6,
                                colonisation_known = 0.3)
      expect_identical(s$datalist, dl)
      n_all <- sum(vapply(dl[-1], function(x) {
        length(x$missing) +
          sum(vapply(x$clades, function(cl) sum(!is.na(cl$nodes$range)), 0))
      }, 0))
      expect_identical(s$n_species, n_all)
    }
  }
  # only endemics go missing, every clade keeps a species in its phylogeny,
  # and only non-endemic singletons get an unknown colonization time
  set.seed(4)
  s <- DAISIE_A_nn_simulate(c(lac = 6, mu = 0.5, K = 30, gam = 0.05,
                              alpha = 1, disp = 0.5), layouts[[1]],
                            sampling_fraction = 0.3, colonisation_known = 0.2)
  cl <- unlist(lapply(s$datalist[-1], function(x) x$clades),
               recursive = FALSE)
  n_missing <- sum(vapply(s$datalist[-1], function(x) length(x$missing), 0))
  expect_gt(n_missing, 0)
  tips <- lapply(cl, function(x) x$nodes[!is.na(x$nodes$type), ])
  expect_true(all(vapply(tips, nrow, 0) >= 1))
  unknown <- vapply(cl, function(x) is.na(x$colonisation_time), NA)
  expect_gt(sum(unknown), 0)
  expect_true(all(vapply(tips[unknown], function(x) {
    nrow(x) == 1 && x$type == "I"
  }, NA)))
  # outside the species range: no datalist
  set.seed(1)
  s <- DAISIE_A_nn_simulate(theta, layouts[[1]], species_range = c(1e5, Inf))
  expect_identical(s$status, "outside")
  expect_null(s$datalist)
  # a simulation with too many species is stopped
  set.seed(1)
  s <- DAISIE_A_nn_simulate(c(lac = 50, mu = 0.5, K = 500, gam = 0.05,
                              alpha = 1, disp = 0.5), layouts[[1]],
                            max_species = 50)
  expect_identical(s$status, "stopped")
  expect_identical(s$stop_reason, "species")
  expect_null(s$datalist)
  expect_gt(s$n_species, 0)
  set.seed(1)
  s <- DAISIE_A_nn_simulate(c(lac = 5, mu = 0.5, K = 20, gam = 0.05,
                              alpha = 1, disp = 0.5), layouts[[1]],
                            max_events = 5)
  expect_identical(s$stop_reason, "events")
  expect_error(DAISIE_A_nn_simulate(theta, layouts[[1]], M = c(1, 2)), "M")
  expect_error(DAISIE_A_nn_simulate(theta[-1], layouts[[1]]), "six")
  expect_error(DAISIE_A_nn_simulate(theta, layouts[[1]],
                                    sampling_fraction = 2), "probabilities")
})

test_that("the summary statistics of a hand-made archipelago are right", {
  f <- DAISIE_A_nn_features(hand_datalist())
  q7 <- function(x, p) as.numeric(stats::quantile(x, p, type = 7))
  col <- c(0.8, 0.25, 0.6)
  bt_p <- c(0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)
  expected <- c(
    logM = log(9), log_present = log(3), frac_present = 2 / 9,
    log_species = log(6), log_clades = log(4), log_clades_multi = log(2),
    frac_I = 0.4, frac_E_single = 0.2, frac_E_clade = 0.4,
    frac_clades_mixed = 1 / 3, log_I = log(3), log_E = log(4),
    frac_present_multi_clade = 0.5, range_frac_1 = 0.6, range_frac_2 = 0.4,
    range_mean_E = 0.5, range_mean_I = 1,
    isl1_log_species = log(4), isl1_log_I = log(3), isl1_log_SIE = log(2),
    isl1_log_clades = log(3), isl2_log_species = log(5), isl2_log_I = log(3),
    isl2_log_SIE = log(3), isl2_log_clades = log(4),
    pair_1_2 = log(3),
    size_q50 = 0, size_q75 = 0.5 * log(3), size_q90 = 0.8 * log(3),
    size_max = log(3), frac_single = 2 / 3, size_mean = log(5 / 3),
    col_q10 = q7(col, 0.1), col_q25 = q7(col, 0.25), col_q50 = 0.6,
    col_q75 = 0.7, col_q90 = q7(col, 0.9), col_mean = 0.55,
    crown_q50 = 0.5, crown_max = 0.5, crown_frac_mean = 0.625,
    stats::setNames(q7(c(0.5, 0.2), bt_p / 100), paste0("bt_q", bt_p)),
    log_nodes = log(3),
    stats::setNames(log1p(vapply(seq(0.975, 0.025, length.out = 20),
                                 function(t) {
                                   sum(c(col, 0.5, 0.2) >= t)
                                 }, 0)), paste0("ltt", 1:20)),
    stats::setNames(q7(c(0.5, 0.2, 0.2), c(0.1, 0.25, 0.5, 0.75, 0.9)),
                    paste0("term_q", c(10, 25, 50, 75, 90))),
    term_mean = 0.3, term_sd = stats::sd(c(0.5, 0.2, 0.2)),
    stats::setNames(rep(0.3, 5), paste0("inter_q", c(10, 25, 50, 75, 90))),
    inter_mean = 0.3, inter_sd = 0, stem_q50 = 0.3, stem_mean = 0.3,
    node_frac_disjoint = 0, node_frac_nested = 1, node_mean_jaccard = 0.5,
    cherry_frac_same_island = 0, cherry_frac_disjoint = 0,
    cherry_frac_I_E = 1, has_multi = 1, has_I = 1, has_E = 1,
    has_widespread = 1, log_maxcount = log(3),
    log_missing = 0, log_missing_ratio = 0, frac_present_missing = 0,
    isl1_log_missing = 0, isl2_log_missing = 0, log_I_unknown = 0,
    frac_I_unknown = 0, log_maxcount_all = log(3))
  expect_identical(names(f), names(expected))
  expect_equal(f, expected, tolerance = 1e-12)
  expect_identical(DAISIE_A_nn_max_count(hand_datalist()), 3)
  # incomplete: two missing endemics (islands 1 and 1-2) and the colonization
  # time of the non-endemic singleton unknown
  f2 <- DAISIE_A_nn_features(hand_datalist_incomplete())
  expected2 <- expected
  col2 <- c(0.8, 0.25)
  expected2[paste0("col_q", c(10, 25, 50, 75, 90))] <-
    q7(col2, c(0.1, 0.25, 0.5, 0.75, 0.9))
  expected2["col_mean"] <- 0.525
  expected2[paste0("ltt", 1:20)] <-
    log1p(vapply(seq(0.975, 0.025, length.out = 20),
                 function(t) sum(c(col2, 0.5, 0.2) >= t), 0))
  expected2[c("log_missing", "log_missing_ratio", "frac_present_missing",
              "isl1_log_missing", "isl2_log_missing", "log_I_unknown",
              "frac_I_unknown", "log_maxcount_all")] <-
    c(log(3), log(7 / 5), 0.5, log(3), log(2), log(2), 1, log(4))
  expect_equal(f2, expected2, tolerance = 1e-12)
  expect_identical(DAISIE_A_nn_max_count(hand_datalist_incomplete()), 4)
  # what is not allowed
  dl <- hand_datalist()
  dl[[2]]$missing <- NA_character_
  expect_error(DAISIE_A_nn_features(dl), "must be known")
  dl <- hand_datalist()
  dl[[2]]$missing <- "1"
  expect_error(DAISIE_A_nn_features(dl), "missing species")
  dl <- hand_datalist()
  dl[[2]]$clades[[1]]$colonisation_time <- NA
  expect_error(DAISIE_A_nn_features(dl), "one non-endemic species")
})

test_that("clades of one species can be made by hand", {
  cl <- DAISIE_A_singleton_clade("110", type = "I", colonisation_time = NA)
  expect_true(is.na(cl$colonisation_time))
  expect_identical(cl$nodes$range, "110")
  dl <- hand_datalist()
  dl[[3]]$clades[[1]] <- cl
  dl[[3]]$clades[[1]]$nodes$range <- "11"
  expect_equal(DAISIE_A_nn_features(dl)[["log_I_unknown"]], log(2))
  expect_error(DAISIE_A_singleton_clade("110", type = "E",
                                        colonisation_time = NA), "non-endemic")
  expect_error(DAISIE_A_singleton_clade("000", colonisation_time = 1),
               "range")
  expect_error(DAISIE_A_singleton_clade("10", colonisation_time = -1),
               "positive")
})

test_that("the summary statistics are finite, scale-free and order-free", {
  for (seed in 1:4) {
    dl <- toy_sim(seed)
    f <- DAISIE_A_nn_features(dl)
    expect_length(f, 96 + 6 * 3 + 3)
    expect_identical(names(f), DAISIE_A_nn_feature_names(3))
    expect_identical(names(f)[1:108], base_names(3))
    expect_true(all(is.finite(f)))
    # the same archipelago in another time unit
    dl2 <- dl
    dl2[[1]]$island_age <- 3.7
    for (e in seq_along(dl2)[-1]) {
      for (k in seq_along(dl2[[e]]$clades)) {
        dl2[[e]]$clades[[k]]$colonisation_time <-
          3.7 * dl2[[e]]$clades[[k]]$colonisation_time
        dl2[[e]]$clades[[k]]$nodes$age <- 3.7 * dl2[[e]]$clades[[k]]$nodes$age
      }
    }
    expect_equal(DAISIE_A_nn_features(dl2), f)
    # the order of the mainland species does not matter
    dl3 <- c(dl[1], rev(dl[-1]))
    expect_equal(DAISIE_A_nn_features(dl3), f)
    expect_equal(round(expm1(f[["log_species"]])),
                 sum(vapply(dl[-1], function(x) {
                   sum(vapply(x$clades, function(cl) {
                     sum(!is.na(cl$nodes$range))
                   }, 0))
                 }, 0)))
  }
  expect_length(DAISIE_A_nn_feature_names(1), 102)
  expect_length(base_names(1), 95)
  expect_length(DAISIE_A_nn_feature_names(5), 96 + 30 + 10)
  # incomplete data are finite and scale-free too
  dl <- toy_sim(5, sampling_fraction = 0.4, colonisation_known = 0.3)
  f <- DAISIE_A_nn_features(dl)
  expect_true(all(is.finite(f)))
  expect_gt(f[["log_missing"]], 0)
  dl2 <- dl
  dl2[[1]]$island_age <- 2.5
  for (e in seq_along(dl2)[-1]) {
    for (k in seq_along(dl2[[e]]$clades)) {
      dl2[[e]]$clades[[k]]$colonisation_time <-
        2.5 * dl2[[e]]$clades[[k]]$colonisation_time
      dl2[[e]]$clades[[k]]$nodes$age <- 2.5 * dl2[[e]]$clades[[k]]$nodes$age
    }
  }
  expect_equal(DAISIE_A_nn_features(dl2), f)
  dl <- hand_datalist()
  dl[[2]]$clades[[1]]$nodes$range[2] <- "1"
  expect_error(DAISIE_A_nn_features(dl), "range")
})

test_that("counts are compared with the training range as whole numbers", {
  dl <- hand_datalist()
  f <- DAISIE_A_nn_features(dl)
  ref <- list(min = f - 0.1, max = f + 0.1)
  ref$min[["log_species"]] <- as.numeric(as.single(log1p(5)))  # 5 species
  ref$max[["log_species"]] <- log1p(5)
  # 5 species: within the range although the stored minimum is rounded
  expect_false(any(DAISIE_A_nn_outside_range(f, ref, 2)))
  f2 <- f
  f2[["log_species"]] <- log1p(4)
  expect_true(DAISIE_A_nn_outside_range(f2, ref, 2)[1, "log_species"])
  expect_true(all(c("logM", "log_maxcount", "ltt1", "pair_1_2",
                    "log_missing", "isl2_log_missing", "log_maxcount_all") %in%
                    unlist(DAISIE_A_nn_count_features(2))))
  expect_false("log_missing" %in%
                 unlist(DAISIE_A_nn_count_features(2, sampling = FALSE)))
})

test_that("the base-R forward pass gives the same log density as PyTorch", {
  for (d in file.path(rep(test_path(c("nn_toy", "nn_toy_sampling")), 2),
                      paste0("member", rep(0:1, each = 2)))) {
    m <- DAISIE_A_nn_read_member(d)
    expect_identical(m$D, 6L)
    X <- as.matrix(utils::read.table(file.path(d, "test_x.txt")))
    Z <- as.matrix(utils::read.table(file.path(d, "test_z.txt")))
    lt <- scan(file.path(d, "test_logp_torch.txt"), quiet = TRUE)
    expect_lt(max(abs(DAISIE_A_nn_logp(m, X, Z) - lt)), 1e-4)
  }
})

test_that("the sampler follows the mixture", {
  d <- file.path(test_path("nn_toy"), "member0")
  m <- DAISIE_A_nn_read_member(d)
  X <- as.matrix(utils::read.table(file.path(d, "test_x.txt")))[1:2, ]
  fw <- list(DAISIE_A_nn_forward(m, X))
  set.seed(3)
  Zs <- DAISIE_A_nn_sample_i(fw, 2, 40000, D = 6)
  p <- fw[[1]]
  w <- exp(p$lw[2, ])
  tri <- DAISIE_A_nn_tri(6)
  mean_th <- as.numeric(w %*% p$mu[2, , ])
  cov_th <- matrix(0, 6, 6)
  for (c in seq_along(w)) {
    L <- diag(p$dg[2, c, ], 6)
    L[cbind(tri$i, tri$j)] <- p$off[2, c, ]
    Sg <- solve(L %*% t(L))
    cov_th <- cov_th + w[c] * (Sg + tcrossprod(p$mu[2, c, ] - mean_th))
  }
  expect_lt(max(abs(colMeans(Zs) - mean_th) / sqrt(diag(cov_th))), 0.05)
  expect_lt(max(abs(stats::cov(Zs) - cov_th) /
                  sqrt(outer(diag(cov_th), diag(cov_th)))), 0.06)
})

test_that("DAISIE_A_NN runs end to end with the toy model", {
  ref <- t(vapply(1:30, function(i) {
    DAISIE_A_nn_features(toy_sim(100 + i))[base_names(3)]
  }, numeric(108)))
  mod <- DAISIE_A_nn_build_model(test_path("nn_toy"), layout = toy_layout(),
                                 prior = DAISIE_A_nn_prior(), ref = ref,
                                 species = c(5, 1000),
                                 info = list(note = "toy"))
  expect_s3_class(mod, "DAISIE_A_nn_model")
  expect_length(mod$members, 2)
  expect_output(print(mod), "n3_line_k2")
  dl <- toy_sim(7)
  dl[[1]]$island_age <- 4  # in million years, say
  r <- DAISIE_A_NN(dl, model = mod, n_draws = 500, seed = 1)
  expect_s3_class(r, "DAISIE_A_nn")
  expect_identical(colnames(r$draws), DAISIE_A_nn_par_names())
  expect_equal(dim(r$draws), c(500, 6))
  expect_true(all(is.finite(r$draws)) && all(r$draws > 0))
  expect_identical(r$lower_K, DAISIE_A_nn_max_count(dl) - 1)
  expect_true(all(r$draws[, "K"] >= r$lower_K))
  s <- r$summary
  expect_equal(s$median_per_time[s$parameter == "mu"],
               s$median[s$parameter == "mu"] / 4)
  expect_equal(s$median_per_time[s$parameter == "K"],
               s$median[s$parameter == "K"])
  expect_true(all(s$lower <= s$median & s$median <= s$upper))
  # reproducible with the seed
  r2 <- DAISIE_A_NN(dl, model = mod, n_draws = 500, seed = 1)
  expect_equal(r2$draws, r$draws)
  expect_output(print(r), "per unit of your")
  expect_equal(summary(r), r$summary)
  grDevices::pdf(NULL)
  expect_silent(plot(r))
  expect_silent(plot(r, which = "pairs"))
  expect_silent(plot(r, per_time = TRUE,
                     marks = list(true = c(lac = 1, mu = 0.5, K = 20),
                                  other = c(gam = 0.01))))
  expect_silent(plot(r, which = "pairs", per_time = TRUE,
                     labels = c(lac = "lac", disp = "disp")))
  expect_silent(plot(r, labels = list(mu = quote(mu[0]))))
  grDevices::dev.off()
  # a model file works too
  f <- tempfile(fileext = ".rds")
  saveRDS(mod, f)
  expect_equal(DAISIE_A_NN(dl, model = f, n_draws = 500, seed = 1)$draws,
               r$draws)
  unlink(f)
  # the K edge: a dataset with many species of one mainland species on one
  # island
  r3 <- DAISIE_A_NN(toy_sim(8, c(lac = 8, mu = 0.3, K = 40, gam = 0.002,
                                 alpha = 1, disp = 0.5)),
                    model = mod, n_draws = 300, check = FALSE)
  expect_gt(r3$lower_K, 5)
  expect_true(all(r3$draws[, "K"] >= r3$lower_K))
  # another layout, another number of islands, data outside the window
  expect_error(DAISIE_A_NN(dl, model = mod,
                           layout = DAISIE_A_nn_layout(3, "full", k = 2)),
               "another layout")
  dl4 <- hand_datalist()
  expect_error(DAISIE_A_NN(dl4, model = mod), "trained")
  dl5 <- dl
  dl5[[1]]$not_present <- dl5[[1]]$not_present + 10
  expect_error(DAISIE_A_NN(dl5, model = mod), "mainland species")
  expect_warning(r5 <- DAISIE_A_NN(dl5, model = mod, n_draws = 50,
                                   check = FALSE), NA)
  expect_match(r5$warnings[1], "mainland species")
  # no model given: the message names the download function
  empty <- tempfile("DAISIE_empty_")
  dir.create(empty)
  old_opt <- options(DAISIE.model_dir = empty)
  err <- tryCatch(DAISIE_A_NN(dl, layout = toy_layout(), n_draws = 10),
                  error = function(e) conditionMessage(e),
                  finally = options(old_opt))
  expect_match(err, "DAISIE_A_nn_download_model", fixed = TRUE)
  expect_error(DAISIE_A_NN(dl), "layout")
  # a downloaded model is found by the name of its layout
  saveRDS(mod, file.path(empty, "DAISIE_A_NN_n3_line_k2_v2.rds"))
  saveRDS(list(), file.path(empty, "DAISIE_A_NN_n3_line_k2_v1.rds"))
  old_opt <- options(DAISIE.model_dir = empty)
  r6 <- tryCatch(DAISIE_A_NN(dl, layout = toy_layout(), n_draws = 500,
                             seed = 1), finally = options(old_opt))
  expect_equal(r6$draws, r$draws)
  unlink(empty, recursive = TRUE)
})

test_that("DAISIE_A_NN handles incomplete data with a model trained for it", {
  sims <- lapply(1:30, function(i) {
    toy_sim(300 + i, sampling_fraction = if (i %% 3 == 0) 1 else 0.5,
            colonisation_known = if (i %% 2 == 0) 1 else 0.4)
  })
  ref <- t(vapply(sims, DAISIE_A_nn_features, numeric(117)))
  mod <- DAISIE_A_nn_build_model(test_path("nn_toy_sampling"),
                                 layout = toy_layout(),
                                 prior = DAISIE_A_nn_prior(), ref = ref,
                                 species = c(5, 5000), max_clades = 1000)
  expect_identical(mod$feature_names, DAISIE_A_nn_feature_names(3))
  expect_false(is.null(mod$sampling))
  expect_equal(mod$sampling$min_fraction,
               min(exp(-ref[, "log_missing_ratio"])), tolerance = 1e-6)
  expect_output(print(mod), "incomplete sampling")
  dl <- toy_sim(9, c(lac = 8, mu = 0.3, K = 40, gam = 0.002, alpha = 1,
                     disp = 0.5), sampling_fraction = 0.6,
                colonisation_known = 0.5)
  f <- DAISIE_A_nn_features(dl)
  expect_gt(f[["log_missing"]], 0)
  r <- DAISIE_A_NN(dl, model = mod, n_draws = 400, seed = 2, check = FALSE)
  expect_identical(r$missing, round(expm1(f[["log_missing"]])))
  expect_identical(r$species, round(expm1(f[["log_species"]])) + r$missing)
  expect_identical(r$lower_K, DAISIE_A_nn_max_count(dl) - 1)
  expect_gte(r$lower_K, round(exp(f[["log_maxcount"]])) - 1)
  expect_true(all(r$draws[, "K"] >= r$lower_K))
  expect_output(print(r), "not in the phylogenies")
  # complete data work too
  r2 <- DAISIE_A_NN(toy_sim(7), model = mod, n_draws = 200, check = FALSE)
  expect_identical(r2$missing, 0)
  # too many clades or species for the model
  mod2 <- mod
  mod2$max_clades <- 2
  expect_error(DAISIE_A_NN(dl, model = mod2), "clades")
  mod2 <- mod
  mod2$species <- c(5, 10)
  expect_error(DAISIE_A_NN(dl, model = mod2), "species")
  # a sampling fraction below that of the training data is warned about
  mod2 <- mod
  mod2$sampling$min_fraction <- 0.99
  expect_match(DAISIE_A_NN(dl, model = mod2, n_draws = 50)$warnings,
               "in the phylogenies", all = FALSE)
  # the reference matrix must match the network
  expect_error(DAISIE_A_nn_build_model(test_path("nn_toy_sampling"),
                                       layout = toy_layout(),
                                       prior = DAISIE_A_nn_prior(),
                                       ref = ref[, base_names(3)],
                                       species = c(5, 5000)), "does not match")
  # a model trained on complete data refuses incomplete data
  ref0 <- ref[, base_names(3)]
  mod0 <- DAISIE_A_nn_build_model(test_path("nn_toy"), layout = toy_layout(),
                                  prior = DAISIE_A_nn_prior(), ref = ref0,
                                  species = c(5, 1000))
  expect_null(mod0$sampling)
  expect_error(DAISIE_A_NN(dl, model = mod0), "complete data only")
})

test_that("the draws of K are mirrored in its lower edge", {
  d <- test_path("nn_toy")
  ref <- t(vapply(1:20, function(i) {
    DAISIE_A_nn_features(toy_sim(200 + i))[base_names(3)]
  }, numeric(108)))
  mod <- DAISIE_A_nn_build_model(d, layout = toy_layout(),
                                 prior = DAISIE_A_nn_prior(), ref = ref,
                                 species = c(5, 1000))
  Xs <- (ref[1, ] - mod$x_mean) / mod$x_sd
  fw <- lapply(mod$members, function(m) DAISIE_A_nn_forward(m, t(Xs)))
  set.seed(5)
  zz <- DAISIE_A_nn_draw_z(mod, fw, 1, 4000)
  # an edge in the middle of the draws of ln K
  edge <- stats::median(zz[, 3])
  set.seed(5)
  z1 <- DAISIE_A_nn_draw_z(mod, fw, 1, 4000, lower_K = exp(edge))
  expect_true(all(z1[, 3] >= edge))
  expect_equal(attr(z1, "share_outside"), attr(zz, "share_outside"))
  # the first draws: those above the edge are kept, those less than 1 below
  # are mirrored, the others are replaced (by draws appended at the end)
  pr <- mod$prior
  box <- rowSums(zz >= rep(pr$meanlog - 8 * pr$sdlog, each = nrow(zz)) &
                   zz <= rep(pr$meanlog + 8 * pr$sdlog, each = nrow(zz))) == 6
  ok <- box & zz[, 3] >= edge - 1
  expected <- zz[ok, ]
  below <- expected[, 3] < edge
  expected[below, 3] <- 2 * edge - expected[below, 3]
  expect_equal(z1[seq_len(sum(ok)), ], expected)
  expect_gt(sum(below), 100)
})

test_that("models are downloaded only to a chosen folder and checked", {
  src <- tempfile("DAISIE_src_")
  dir.create(src)
  file <- "DAISIE_A_NN_toy_v1.rds"
  saveRDS(list(a = 1), file.path(src, file))
  reg <- data.frame(layout = "toy", version = "v1", ref = "develop",
                    file = file,
                    md5 = unname(tools::md5sum(file.path(src, file))),
                    size = file.size(file.path(src, file)),
                    stringsAsFactors = FALSE)
  dest <- tempfile("DAISIE_dest_")
  out <- DAISIE_A_nn_download(reg, dest = dest, quiet = TRUE, base_url = src)
  expect_true(file.exists(out))
  expect_identical(unname(tools::md5sum(out)), reg$md5)
  # already there
  expect_message(DAISIE_A_nn_download(reg, dest = dest, base_url = src),
                 "already there")
  # a file:// address
  dest2 <- tempfile("DAISIE_dest_")
  out2 <- DAISIE_A_nn_download(reg, dest = dest2, quiet = TRUE,
                               base_url = paste0("file://", src))
  expect_true(file.exists(out2))
  # a wrong checksum: nothing is kept
  reg_bad <- reg
  reg_bad$md5 <- "0123456789abcdef0123456789abcdef"
  dest3 <- tempfile("DAISIE_dest_")
  expect_error(DAISIE_A_nn_download(reg_bad, dest = dest3, quiet = TRUE,
                                    base_url = src), "checksum")
  expect_false(file.exists(file.path(dest3, file)))
  # no folder chosen: refused in a non-interactive session, asked otherwise
  old_opt <- options(DAISIE.model_dir = NULL)
  expect_error(DAISIE_A_nn_download(reg, quiet = TRUE, base_url = src,
                                    is_interactive = FALSE), "consent")
  expect_error(DAISIE_A_nn_download(reg, quiet = TRUE, base_url = src,
                                    is_interactive = TRUE,
                                    ask = function(msg) FALSE), "Cancelled")
  options(old_opt)
  expect_error(DAISIE_A_nn_download(reg, dest = dest3, base_url = "http://x"),
               "https")
  # a file that is not there
  expect_error(DAISIE_A_nn_download(reg, dest = dest3, quiet = TRUE,
                                    base_url = tempfile()), "not found")
  # unknown layouts
  expect_error(DAISIE_A_nn_download_model("no_such_layout"), "No trained")
  unlink(c(src, dest, dest2, dest3), recursive = TRUE)
})
