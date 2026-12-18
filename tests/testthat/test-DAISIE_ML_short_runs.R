# Short runs of the maximum likelihood functions, with few parameters and
# few iterations of the optimizer, for options and functions whose full
# runs take too long for the tests (their results are tested elsewhere or in
# skipped tests)

test_that("DAISIE_ML with the equilibrium model (eqmodel = 1)", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  msgs <- testthat::capture_messages(invisible(capture.output(
    out <- DAISIE_ML(datalist = Galapagos_datalist,
                     initparsopt = 2.5, idparsopt = 1,
                     parsfix = c(Inf, 0.009, 1.01), idparsfix = 3:5,
                     eqmodel = 1, res = 30, tol = c(1e-2, 1e-2, 1e-2),
                     maxiter = 100)
  )))
  expect_true(any(grepl("You are assuming equilibrium", msgs)))
  expect_true(any(grepl("expected number of endemics", msgs)))
  expect_equal(out$conv, 0)
  # mu follows from the equilibrium
  pars1 <- c(out$lambda_c, out$mu, out$K, out$gamma, out$lambda_a)
  eq <- DAISIE:::DAISIE_eq(Galapagos_datalist, pars1,
                           c(30, 0, 0, 0, 1, 1e-2, 1e-2, 1e-2, 100, 0.95,
                             0.98))
  expect_equal(eq, pars1)
})

test_that("DAISIE_ML with two types of species and cond = 1", {
  utils::data(Galapagos_datalist_2types, package = "DAISIE")
  msgs <- testthat::capture_messages(invisible(capture.output(
    out <- DAISIE_ML(datalist = Galapagos_datalist_2types,
                     initparsopt = 0.38, idparsopt = 1,
                     parsfix = c(0.55, Inf, 0.004, 1.1, 2.28, Inf, 0.163),
                     idparsfix = c(2, 3, 4, 5, 6, 8, 11),
                     idparsnoshift = c(7, 9, 10), cond = 1, res = 30,
                     tol = c(1e-2, 1e-2, 1e-2), maxiter = 3)
  )))
  expect_true(any(grepl("minimum number of colonizations is changed to 2",
                        msgs)))
})

test_that("DAISIE_ML of DAISIE_DE with equal extinction rates", {
  skip_on_cran()
  utils::data(Galapagos_datalist, package = "DAISIE")
  expect_warning(invisible(capture.output(suppressMessages(
    DAISIE_ML(datalist = Galapagos_datalist,
              initparsopt = c(2.5, 2.7), idparsopt = c(1, 3),
              parsfix = c(2.7, 0.009, 1.01), idparsfix = c(2, 4, 5),
              ddmodel = 0,
              CS_version = list(model = 1, function_to_optimize = "DAISIE_DE",
                                sampling = "n"),
              equal_extinction = TRUE, tol = c(1e-2, 1e-2, 1e-2),
              maxiter = 2)
  ))), "inconsistent")
})

test_that("DAISIE_SR_ML_CS: a short optimization", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  msgs <- testthat::capture_messages(invisible(capture.output(
    out <- DAISIE_SR_ML_CS(
      datalist = Galapagos_datalist,
      initparsopt = 2.5, idparsopt = 1,
      parsfix = c(2.7, 20, 0.009, 1.01, 2.6, 2.7, 20, 0.009, 1.01, 1),
      idparsfix = 2:11, idparsnoshift = NULL, ddmodel = 11, res = 30,
      tol = c(1e-2, 1e-2, 1e-2), maxiter = 100, verbose = 1,
      max_steps = 1e6)
  )))
  expect_equal(names(out), c("lambda_c", "mu", "K", "gamma", "lambda_a",
                             "lambda_c2", "mu2", "K2", "gamma2", "lambda_a2",
                             "tshift", "loglik", "df", "conv"))
  expect_equal(out$conv, 0)
  expect_equal(out$df, 1)
  expect_gt(out$loglik, -84.4024)
  expect_true(any(grepl("Maximum likelihood parameter estimates", msgs)))
  # the default limit of the steps of the C++ solvers is restored
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  # an impossible start: K is smaller than the largest clade
  expect_warning(invisible(capture.output(suppressMessages(
    out <- DAISIE_SR_ML_CS(
      datalist = Galapagos_datalist,
      initparsopt = 2.5, idparsopt = 1,
      parsfix = c(2.7, 5, 0.009, 1.01, 2.6, 2.7, 5, 0.009, 1.01, 1),
      idparsfix = 2:11, idparsnoshift = NULL, ddmodel = 11, res = 30,
      maxiter = 10)
  ))), "equal to 0 or below machine precision")
  expect_true(is.na(out$loglik))
})

test_that("DAISIE_MW_ML: a short optimization", {
  utils::data(archipelagos41, package = "DAISIE")
  msgs <- testthat::capture_messages(invisible(capture.output(
    out <- DAISIE_MW_ML(
      datalist = archipelagos41[1:2],
      initparsopt = 0.04, idparsopt = 1,
      parsfix = c(0, 1.95, 0.15, Inf, 0, 67, 0.29, 0.06, 0.38, 0.027),
      idparsfix = 2:11, res = 10, ddmodel = 0, cpus = 1, parallel = "no",
      distance_type = "continent", distance_dep = "area_interactive_clado",
      tol = c(1e-2, 1e-2, 1e-2), maxiter = 100, verbose = 1,
      max_steps = 1e6)
  )))
  expect_equal(out$conv, 0)
  expect_equal(out$df, 1)
  expect_gt(out$loglik, -80.0083)
  expect_true(any(grepl("You are optimizing: lambda_c0", msgs)))
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  # a loglikelihood that cannot be computed is set to -Inf
  real_loglik <- DAISIE:::DAISIE_loglik_CS_islands
  n_calls <- 0
  testthat::local_mocked_bindings(
    DAISIE_loglik_CS_islands = function(...) {
      n_calls <<- n_calls + 1
      if (n_calls == 1) real_loglik(...) else NaN
    },
    .package = "DAISIE"
  )
  expect_warning(msgs <- testthat::capture_messages(invisible(capture.output(
    out <- DAISIE_MW_ML(
      datalist = archipelagos41[1:2],
      initparsopt = 0.04, idparsopt = 1,
      parsfix = c(0, 1.95, 0.15, Inf, 0, 67, 0.29, 0.06, 0.38, 0.027),
      idparsfix = 2:11, res = 10, ddmodel = 0, cpus = 1, parallel = "no",
      distance_type = "continent", distance_dep = "area_interactive_clado",
      maxiter = 5)
  ))), "has not converged")
  expect_true(any(grepl("could not be computed for", msgs)))
})

test_that("DAISIE_ML of the relaxed-rate model (DAISIE_ML4): short runs", {
  skip_on_cran()
  utils::data(Galapagos_datalist, package = "DAISIE")
  ml4 <- function(tol, maxiter, verbose) {
    DAISIE_ML(
      datalist = Galapagos_datalist[1:3],
      initparsopt = 0.5, idparsopt = 6,
      parsfix = c(2.5, 2.7, Inf, 0.009, 1.01), idparsfix = 1:5, res = 15,
      CS_version = create_CS_version(model = 2,
                                     relaxed_par = "cladogenesis",
                                     par_sd = 0.5, par_upper_bound = Inf),
      tol = tol, maxiter = maxiter, verbose = verbose)
  }
  # not converged in one iteration
  expect_warning(msgs <- testthat::capture_messages(invisible(capture.output(
    out <- ml4(tol = c(1e-6, 1e-6, 1e-6), maxiter = 1, verbose = 1)
  ))), "has not converged")
  expect_true(is.na(out$loglik))
  expect_true(any(grepl("You are optimizing: sd", msgs)))
  # converged with a large tolerance
  msgs <- testthat::capture_messages(invisible(capture.output(suppressWarnings(
    out <- ml4(tol = c(0.2, 0.2, 0.2), maxiter = 20, verbose = 0)
  ))))
  expect_equal(out$conv, 0)
  expect_equal(names(out), c("lambda_c", "mu", "K", "gamma", "lambda_a", "sd",
                             "loglik", "df", "conv"))
  expect_true(is.finite(out$loglik))
})

test_that("TRAISIE_ml: a short optimization", {
  skip_on_cran()
  utils::data(Galapagos_datalist, package = "DAISIE")
  datalist <- Galapagos_datalist
  datalist[[1]]$Mainland_pool_sizes <- c(550, 550)
  datalist[[1]]$M0 <- datalist[[1]]$not_present / 2
  datalist[[1]]$M1 <- datalist[[1]]$not_present / 2
  datalist[[1]]$not_present_by_state <- c(datalist[[1]]$M0,
                                          datalist[[1]]$M1)
  datalist[[1]]$not_present_NA <- 0
  set.seed(1)
  for (i in 2:length(datalist)) {
    if (length(datalist[[i]]$branching_times) > 2) {
      datalist[[i]]$phylogeny <-
        DDD::brts2phylo(datalist[[i]]$branching_times[-c(1, 2)])
      datalist[[i]]$phylogeny$root.edge <- 0
      num_tips <- length(datalist[[i]]$phylogeny$tip.label)
    } else {
      datalist[[i]]$phylogeny <- NA
      num_tips <- 1
    }
    datalist[[i]]$sampling_fraction <- rep(1, 2)
    datalist[[i]]$traits <- sample(c(0, 1), size = num_tips, replace = TRUE)
    datalist[[i]]$root_state <- c(0.5, 0.5)
  }
  idparslist <- list(c(1, 1), c(2, 2), c(3, 3), c(4, 4),
                     matrix(c(7, 6, 5, 7), 2, 2,
                            dimnames = list(c("0", "1"), c("0", "1"))),
                     matrix(8, 2, 2))
  msgs <- testthat::capture_messages(invisible(capture.output(
    out <- TRAISIE_ml(datalist = datalist,
                      num_observed_states = 2,
                      num_hidden_states = 1,
                      idparslist = idparslist,
                      idparsopt = 1,
                      initparsopt = 2.5,
                      idparsfix = 2:8,
                      parsfix = c(2.7, 0.009, 1.01, 0.001, 0.001, 0, 0),
                      tol = c(1e-2, 1e-2, 1e-2),
                      maxiter = 50,
                      verbose = 1)
  )))
  expect_true(any(grepl("You are optimizing", msgs)))
  expect_equal(out$conv, 0)
  expect_true(is.finite(out$ML))
  # a loglikelihood that cannot be computed is set to -Inf
  real_loglik <- TRAISIE_loglik_CS
  n_calls <- 0
  testthat::local_mocked_bindings(
    TRAISIE_loglik_CS = function(...) {
      n_calls <<- n_calls + 1
      if (n_calls == 1) real_loglik(...) else NaN
    },
    .package = "DAISIE"
  )
  # (all further parameter sets are -Inf: the optimizer does not converge,
  # which is an error in TRAISIE_ml())
  msgs <- testthat::capture_messages(invisible(capture.output(
    expect_error(
      TRAISIE_ml(datalist = datalist, num_observed_states = 2,
                 num_hidden_states = 1, idparslist = idparslist,
                 idparsopt = 1, initparsopt = 2.5, idparsfix = 2:8,
                 parsfix = c(2.7, 0.009, 1.01, 0.001, 0.001, 0, 0),
                 maxiter = 5),
      "has not converged")
  )))
  expect_true(any(grepl("could not be computed for", msgs)))
})

test_that("DAISIE_A_ML: a NaN loglikelihood is set to -Inf", {
  skip_on_cran()
  pars <- DAISIE_A_create_pars(n_islands = 1, lac = 1, mu = 0.3, gam = 0.05,
                               alpha = 0.5, k = 1, clado_single = "split")
  set.seed(4)
  sims <- DAISIE_A_sim(time = 3, M = 40, pars = pars, replicates = 1,
                       verbose = FALSE)
  dl <- DAISIE_A_sim_to_datalist(sims[[1]])
  start <- DAISIE_A_create_pars(n_islands = 1, lac = 0.5, mu = 0.5,
                                gam = 0.05, alpha = 0.5, k = 1,
                                clado_single = "split")
  real_loglik <- DAISIE_A_loglik
  n_calls <- 0
  testthat::local_mocked_bindings(
    DAISIE_A_loglik = function(...) {
      n_calls <<- n_calls + 1
      if (n_calls == 1) real_loglik(...) else NaN
    },
    .package = "DAISIE"
  )
  msgs <- testthat::capture_messages(
    fit <- DAISIE_A_ML(dl, start, estimate = "lac",
                       optimpars = c(1e-3, 1e-3, 1e-5, 5))
  )
  expect_true(any(grepl("could not be computed for", msgs)))
  expect_equal(fit$lac, 0.5)
})
