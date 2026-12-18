test_that("DAISIE_ML_CS: DAISIE_DE with equal_extinction = TRUE matches DAISIE", {
  skip_on_cran()
  utils::data(Galapagos_datalist)

  invisible(capture.output(ML_estimates_DAISIE <- DAISIE_ML_CS(
    datalist = Galapagos_datalist,
    initparsopt = c(2.550682, 2.683817, 0.009344, 1.00728),
    idparsopt = c(1, 2, 4, 5),
    parsfix = Inf,
    idparsfix = 3,
    ddmodel = 0,
    verbose = 0,
    methode = 'odeint::runge_kutta_cash_karp54',
    tolint = c(1e-8, 1e-8), # slightly faster
    CS_version = list(
      model = 1,
      function_to_optimize = "DAISIE")
  )))

  invisible(capture.output(ML_estimates_DAISIE_DE <- DAISIE_ML_CS(
    datalist = Galapagos_datalist,
    initparsopt = c(2.550682, 2.683817, 0.009344, 1.00728),
    idparsopt = c(1, 2, 4, 5),
    parsfix = Inf,
    idparsfix = 3,
    ddmodel = 0,
    verbose = 0,
    methode = 'odeint::runge_kutta_cash_karp54',
    CS_version = list(model = 1,
                      function_to_optimize = 'DAISIE_DE',
                      sampling = 'rho'),
    equal_extinction = TRUE
  )))

  testthat::expect_equal(ML_estimates_DAISIE_DE$loglik, ML_estimates_DAISIE$loglik, tol = 1E-6)
  testthat::expect_equal(ML_estimates_DAISIE_DE, ML_estimates_DAISIE, tol = 1E-3)

  utils::data(made_up_datalist)

  # DAISIE truncates the number of species at pars2[1] = 50, DAISIE_DE does
  # not. Cladogenesis well below extinction (1.5 versus 2.68) keeps the
  # truncation error small; near-critical rates needed pars2[1] = 100, which
  # is about 15 times slower (the two-dimensional system for a maximum
  # colonization time has pars2[1]^2 states).
  pars1 <- c(1.5, 2.678781, 2.678781, 0.009326754, 1.008583)
  loglik_DE <- DAISIE_DE_loglik_CS(pars1 = pars1,
                                  pars2 = c(50, 11, 0, 0),
                                  datalist = made_up_datalist,
                                  methode = "lsodes",
                                  abstolint = 1e-10,
                                  reltolint = 1e-10,
                                  equal_extinction = TRUE)
  pars1[3] <- Inf
  pars1[6] <- 0
  loglik <- DAISIE_loglik_CS(pars1 = pars1,
                             pars2 = c(50, 11, 0, 0),
                             datalist = made_up_datalist,
                             methode = "odeint::runge_kutta_cash_karp54",
                             abstolint = 1e-10,
                             reltolint = 1e-10,
                             CS_version = list(model = 1, function_to_optimize = "DAISIE", sampling = 'n'))
  testthat::expect_equal(loglik_DE, loglik, tol = 1E-4)

  utils::data(Biwa_datalist)
  pars1 <- c(1.5, 2.678781, 2.678781, 0.009326754, 1.008583)
  loglik_DE <- DAISIE_DE_loglik_CS(pars1 = pars1,
                      pars2 = c(50, 11, 0, 2),
                      datalist = Biwa_datalist,
                      methode = "lsodes",
                      abstolint = 1e-10,
                      reltolint = 1e-10,
                      equal_extinction = TRUE)
  pars1[3] <- Inf
  pars1[6] <- 0
  loglik <- DAISIE_loglik_CS(pars1 = pars1,
                   pars2 = c(50, 11, 0, 2),
                   datalist = Biwa_datalist,
                   methode = "odeint::runge_kutta_cash_karp54",
                   abstolint = 1e-10,
                   reltolint = 1e-10,
                   CS_version = list(model = 1, function_to_optimize = "DAISIE", sampling = 'n'))
  testthat::expect_equal(loglik_DE, loglik, tol = 1E-4)
  })

test_that("DAISIE_DE and DAISIE give same results when there are missing species", {
  skip_on_cran()
  pars1 <- c(0.2, 0.1, 0.1, 0.02, 0.03)
  brts <- c(4.000, 0.855)
  missnumspec <- 5
  S <- length(brts) - 1
  fac <- S * (log(S) - log(S + missnumspec))

  loglik_DE <- DAISIE:::DAISIE_DE_logpES(brts = brts,
                                missnumspec = missnumspec,
                                pars1 = pars1,
                                stac = 2,
                                methode = "odeint::runge_kutta_cash_karp54",
                                reltolint = 1e-16,
                                abstolint = 1e-16) + fac
  pars1[3] <- Inf
  lik <- 0
  for(i in 0:300) {
    lik <- lik + exp(dbinom(i, S + i,prob = missnumspec/(S + missnumspec), log = TRUE) +
                       DAISIE:::DAISIE_loglik(brts = brts,
                                              pars2 = c(150, 0, 0, 0),
                                              pars1 = pars1,
                                              stac = 2,
                                              missnumspec = i,
                                              methode = "odeint::runge_kutta_fehlberg78",
                                              reltolint = 1e-16,
                                              abstolint = 1e-16))
  }
  loglik <- log(lik)
  testthat::expect_equal(loglik, loglik_DE)
})

test_that("DAISIE_DE gives output when extinction rates between endemic and non-endemic species differ", {
  skip_on_cran()
  utils::data(Galapagos_datalist)
  invisible(capture.output(ML_estimates_DAISIE_DE <- DAISIE_ML_CS(
    datalist = Galapagos_datalist,
    initparsopt = c(2.550682, 2.683817, 2.683817, 0.009344, 1.00728),
    idparsopt = c(1, 2, 3, 4, 5),
    idparsfix = NULL,
    parsfix = NULL,
    ddmodel = 0,
    verbose = 0,
    methode = 'odeint::runge_kutta_cash_karp54',
    CS_version = list(model = 1,
                      function_to_optimize = 'DAISIE_DE',
                      sampling = 'rho'),
    equal_extinction = FALSE
  )))

  testthat::expect_false(ML_estimates_DAISIE_DE[2] == ML_estimates_DAISIE_DE[3])
  testthat::expect_true(names(ML_estimates_DAISIE_DE)[3] == 'mu_NE')
})
