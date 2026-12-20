test_that("check_CS_version accepts the valid options", {
  expect_silent(check_CS_version(1))
  expect_silent(check_CS_version(list(model = 1)))
  for (fun in c("DAISIE", "DAISIE_approx", "DAISIE_DE")) {
    for (sampling in c("n", "rho")) {
      cs <- list(model = 1, function_to_optimize = fun, sampling = sampling)
      expect_identical(check_CS_version(cs), cs)
    }
  }
  expect_silent(check_CS_version(create_CS_version()))
  expect_silent(check_CS_version(
    create_CS_version(function_to_optimize = "DAISIE_DE", sampling = "rho")))
})

test_that("check_CS_version rejects other values", {
  for (fun in list("DAISIE-DE", "daisie", "DAISIE_de", NA, 1,
                   c("DAISIE", "DAISIE_DE"))) {
    expect_error(
      check_CS_version(list(model = 1, function_to_optimize = fun,
                            sampling = "n")),
      "function_to_optimize must be"
    )
  }
  for (sampling in list("Rho", "N", "", NA, 1, c("n", "rho"))) {
    expect_error(
      check_CS_version(list(model = 1, function_to_optimize = "DAISIE_DE",
                            sampling = sampling)),
      "sampling must be"
    )
  }
  expect_error(create_CS_version(function_to_optimize = "DAISIE-DE"),
               "function_to_optimize must be")
  expect_error(create_CS_version(function_to_optimize = "DAISIE_DE",
                                 sampling = "Rho"),
               "sampling must be")
})

test_that("the likelihood stops at a misspelt option instead of ignoring it", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  datalist <- Galapagos_datalist
  datalist[[4]]$missing_species <- 2 # the finches
  pars1 <- c(2.5, 2.7, Inf, 0.009, 0.01)
  pars2 <- c(100, 0, 0, 0)
  loglik <- function(CS_version) {
    DAISIE_loglik_CS(pars1 = pars1, pars2 = pars2, datalist = datalist,
                     CS_version = CS_version)
  }
  # "DAISIE-DE" computed the standard likelihood and "Rho" n-sampling
  expect_error(loglik(list(model = 1, function_to_optimize = "DAISIE-DE",
                           sampling = "rho")),
               "function_to_optimize must be")
  expect_error(loglik(list(model = 1, function_to_optimize = "DAISIE_DE",
                           sampling = "Rho")),
               "sampling must be")
  # without sampling, DAISIE_DE uses n-sampling (it stopped with "missing
  # value where TRUE/FALSE needed")
  loglik_n <- loglik(list(model = 1, function_to_optimize = "DAISIE_DE",
                          sampling = "n"))
  loglik_rho <- loglik(list(model = 1, function_to_optimize = "DAISIE_DE",
                            sampling = "rho"))
  expect_equal(loglik(list(model = 1, function_to_optimize = "DAISIE_DE")),
               loglik_n)
  expect_false(isTRUE(all.equal(loglik_n, loglik_rho)))
  # n-sampling with DAISIE_DE gives the standard likelihood
  expect_equal(loglik_n, loglik(list(model = 1, function_to_optimize = "DAISIE",
                                     sampling = "n")),
               tolerance = 1e-6)
  # a numeric CS_version is the model
  expect_equal(loglik(1), loglik_n, tolerance = 1e-6)
})

test_that("the ML functions stop at a misspelt option before optimizing", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  bad <- list(model = 1, function_to_optimize = "DAISIE-DE", sampling = "n")
  expect_error(
    DAISIE_ML_CS(datalist = Galapagos_datalist,
                 initparsopt = c(2.5, 2.7, 0.009, 1.01),
                 idparsopt = c(1, 2, 4, 5), parsfix = Inf, idparsfix = 3,
                 ddmodel = 0, CS_version = bad),
    "function_to_optimize must be"
  )
  expect_error(
    DAISIE_MW_ML(datalist = NULL, initparsopt = NULL, idparsopt = NULL,
                 parsfix = NULL, idparsfix = NULL, CS_version = bad),
    "function_to_optimize must be"
  )
  sr <- function(CS_version) {
    DAISIE_SR_ML_CS(
      datalist = Galapagos_datalist,
      initparsopt = 2.5, idparsopt = 1,
      parsfix = c(2.7, 20, 0.009, 1.01, 2.6, 2.7, 20, 0.009, 1.01, 1),
      idparsfix = 2:11, idparsnoshift = NULL, ddmodel = 11, res = 30,
      CS_version = CS_version)
  }
  expect_error(sr(bad), "function_to_optimize must be")
  # the shift model computes only the standard likelihood
  expect_error(sr(list(model = 1, function_to_optimize = "DAISIE_DE",
                       sampling = "n")),
               "only available with")
})

test_that("DAISIE_ML with DAISIE_DE and no sampling uses n-sampling", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  # 20 iterations do not converge (warning); only the equality matters here
  ml <- function(CS_version) {
    invisible(capture.output(out <- suppressWarnings(DAISIE_ML_CS(
      datalist = Galapagos_datalist,
      initparsopt = c(2.55, 2.68, 0.0093, 1.0),
      idparsopt = c(1, 2, 4, 5),
      parsfix = Inf,
      idparsfix = 3,
      ddmodel = 0,
      maxiter = 20,
      verbose = -1,
      CS_version = CS_version
    ))))
    out
  }
  expect_equal(ml(list(model = 1, function_to_optimize = "DAISIE_DE")),
               ml(list(model = 1, function_to_optimize = "DAISIE_DE",
                       sampling = "n")))
})

test_that("DAISIE_DE_loglik_CS stops at a misspelt sampling", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  de <- function(sampling) {
    DAISIE_DE_loglik_CS(pars1 = c(2.5, 2.7, 2.7, 0.009, 0.01),
                        pars2 = c(100, 0, 0, 0),
                        datalist = Galapagos_datalist,
                        sampling = sampling)
  }
  expect_true(is.finite(de("rho")))
  expect_error(de("Rho"), "sampling must be")
  expect_error(de(NULL), "sampling must be")
  expect_error(DAISIE_DE_n_method("nsampling"), "sampling must be")
})
