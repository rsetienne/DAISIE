# A loglikelihood that cannot be computed (NaN or NA) is set to -Inf in the
# functions that the optimizers of the ML functions maximize; it is counted
# and reported (DAISIE_ml_problem(), DAISIE_ml_problems_report())

nan_choosepar <- function(mocked, call) {
  # mocked: name of the loglikelihood function that returns NaN
  env <- parent.frame()
  DAISIE:::DAISIE_ml_problems_reset()
  bindings <- stats::setNames(list(function(...) NaN), mocked)
  do.call(testthat::local_mocked_bindings,
          c(bindings, list(.package = "DAISIE", .env = environment())))
  expect_message(ll <- eval(call, env), "could not be computed")
  expect_equal(ll, -Inf)
  expect_message(DAISIE:::DAISIE_ml_problems_report(verbose = 0),
                 "could not be computed for 1 parameter set")
}

test_that("a NaN loglikelihood gives -Inf in all ML wrappers", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  trpars <- pars1 / (1 + pars1)
  verbose <- 2
  # DAISIE_ML1
  nan_choosepar("DAISIE_loglik_all", quote(
    DAISIE:::DAISIE_loglik_all_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsnoshift = 6:10, idparseq = NULL,
      pars2 = c(100, 11, 0, verbose, NA, 0), datalist = Galapagos_datalist,
      methode = "lsodes")))
  # DAISIE_ML2 (several islands)
  nan_choosepar("DAISIE_loglik_CS_islands", quote(
    DAISIE:::DAISIE_loglik_all_choosepar2(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsmat = rbind(1:5, 1:5),
      pars2 = c(100, 11, 0, verbose),
      datalist = list(Galapagos_datalist, Galapagos_datalist),
      methode = "lsodes")))
  # DAISIE_ML4 (relaxed rate)
  nan_choosepar("DAISIE_loglik_all", quote(
    DAISIE:::DAISIE_loglik_all_choosepar4(
      trparsopt = c(trpars, 0.5), trparsfix = numeric(0), idparsopt = 1:6,
      idparsfix = NULL, pars2 = c(100, 11, 0, verbose, NA),
      datalist = Galapagos_datalist, methode = "lsodes",
      CS_version = create_CS_version(model = 2,
                                     relaxed_par = "cladogenesis",
                                     par_sd = 1, par_upper_bound = Inf))))
  # DAISIE_ML_IW
  nan_choosepar("DAISIE_loglik_IW", quote(
    DAISIE:::DAISIE_loglik_IW_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, pars2 = c(100, 11, 0, verbose), M = 1000,
      datalist = Galapagos_datalist)))
  # DAISIE_ML_time
  nan_choosepar("DAISIE_loglik_all", quote(
    DAISIE:::DAISIE_loglik_all_choosepar_time(
      trparsopt = c(trpars, 0.5, 0.5), trparsfix = numeric(0),
      idparsopt = 1:7, idparsfix = NULL,
      pars2 = c(100, 11, 0, verbose, 1, 0),
      area_pars = c(5000, 1500, 0.3, 12, 0, 0, 0),
      datalist = Galapagos_datalist, methode = "lsodes")))
  # DAISIE_DE
  nan_choosepar("DAISIE_DE_loglik_CS", quote(
    DAISIE:::DAISIE_DE_loglik_all_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsnoshift = 6:10, idparseq = NULL,
      pars2 = c(100, 11, 0, verbose, NA, 0),
      datalist = Galapagos_datalist)))
  # DAISIE_SR_ML_CS
  nan_choosepar("DAISIE_SR_loglik_CS", quote(
    DAISIE:::DAISIE_SR_loglik_all_choosepar(
      trparsopt = c(trpars, 0.5), trparsfix = numeric(0),
      idparsopt = c(1:5, 11), idparsfix = NULL, idparsnoshift = 6:10,
      pars2 = c(100, 11, 0, verbose), datalist = Galapagos_datalist,
      methode = "lsodes",
      CS_version = list(model = 1, function_to_optimize = "DAISIE",
                        sampling = "n"))))
})

test_that("DAISIE_ml_problem counts solver failures and NaN loglikelihoods", {
  DAISIE:::DAISIE_ml_problems_reset()
  expect_silent(DAISIE:::DAISIE_ml_problem("nan", verbose = 1))
  expect_message(DAISIE:::DAISIE_ml_problem("nan", verbose = 2),
                 "numerical problems")
  expect_message(DAISIE:::DAISIE_ml_problem("solver", verbose = 2,
                                            detail = "too many steps"),
                 "too many steps")
  msgs <- testthat::capture_messages(
    DAISIE:::DAISIE_ml_problems_report(verbose = 0))
  expect_match(msgs[1], "ODE solver failed for 1 parameter set ")
  expect_match(msgs[2], "could not be computed for 2 parameter sets")
  expect_match(msgs[2], "they were set to -Inf")
  expect_silent(DAISIE:::DAISIE_ml_problems_report(verbose = -1))
  DAISIE:::DAISIE_ml_problems_reset()
})

test_that("DAISIE_ml_trace reports parameter values outside their range", {
  DAISIE:::DAISIE_ml_problems_reset()
  fun <- function(trparsopt) -sum(trparsopt)
  traced <- DAISIE:::DAISIE_ml_trace(fun, parnames = c("a", "b"),
                                     verbose = 2, optimmethod = "simplex")
  expect_message(traced(c(0.5, 1.5)), "outside their range")
  expect_message(traced(c(0.5, 0.5)), "a = 1, b = 1: loglik = -1")
  expect_identical(
    DAISIE:::DAISIE_ml_trace(fun, parnames = c("a", "b"), verbose = 0,
                             optimmethod = "simplex"),
    fun)
  DAISIE:::DAISIE_ml_problems_reset()
})
