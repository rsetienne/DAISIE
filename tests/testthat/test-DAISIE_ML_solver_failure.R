# A failed integration of the likelihood equations gives the loglikelihood
# -Inf inside a maximum likelihood optimization (the optimizer moves away from
# such parameters), instead of stopping the optimization with an error.

test_that("DAISIE_loglik_for_optimizer gives -Inf for a failed integration only", {
  expect_equal(DAISIE:::DAISIE_loglik_for_optimizer(-12.5), -12.5)
  DAISIE:::DAISIE_ml_problems_reset()
  msgs <- c("cpp_daisie_cs_runmod: too many steps",
            "Max number of iterations exceeded (500). A new step size was not found.",
            "daisie_stiff: step size underflow in rosenbrock4",
            "DAISIE_A likelihood: maximum number of integration steps reached",
            "the ODE solver failed: deSolve stopped at t = 1 instead of t = 2")
  for (msg in msgs) {
    # reported for each parameter set from verbose = 2
    expect_message(
      ll <- DAISIE:::DAISIE_loglik_for_optimizer(stop(msg), verbose = 2),
      "set to -Inf"
    )
    expect_equal(ll, -Inf)
    expect_silent(ll <- DAISIE:::DAISIE_loglik_for_optimizer(stop(msg),
                                                             verbose = 1))
    expect_equal(ll, -Inf)
  }
  # and counted for the summary at the end of the optimization (verbose 0)
  expect_message(DAISIE:::DAISIE_ml_problems_report(verbose = 0),
                 "The ODE solver failed for 10 parameter sets")
  expect_silent(DAISIE:::DAISIE_ml_problems_report(verbose = -1))
  # other errors are passed on
  expect_error(DAISIE:::DAISIE_loglik_for_optimizer(stop("something else")),
               "something else")
})

test_that("DAISIE_ode stops when deSolve does not reach the last time", {
  blow_up <- function(t, y, parms) list(y^2)   # y = 1 / (1 - t)
  ok <- DAISIE:::DAISIE_ode(y = c(a = 1), times = c(0, 0.5), func = blow_up,
                            parms = NULL, method = "lsodes")
  expect_equal(unclass(ok),
               unclass(deSolve::ode(y = c(a = 1), times = c(0, 0.5),
                                    func = blow_up, parms = NULL,
                                    method = "lsodes")))
  expect_equal(ok[2, 2], c(a = 2), tolerance = 1e-3)
  for (m in c("lsoda", "lsodes")) {
    # deSolve warns and returns the state where it stopped (t < 1) as the
    # last row; DAISIE_ode stops instead
    expect_error(
      suppressWarnings(capture.output(
        DAISIE:::DAISIE_ode(y = c(a = 1), times = c(0, 2), func = blow_up,
                            parms = NULL, method = m))),
      "the ODE solver failed"
    )
  }
})

test_that("a deSolve failure inside the likelihood gives -Inf in the ML wrapper", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  trpars <- pars1 / (1 + pars1)
  testthat::local_mocked_bindings(
    DAISIE_ode = function(...) {
      stop("the ODE solver failed: deSolve stopped at t = 1 instead of t = 4",
           call. = FALSE)
    },
    .package = "DAISIE"
  )
  expect_error(
    DAISIE_loglik_all(pars1, c(100, 11, 0, 0), Galapagos_datalist,
                      methode = "lsodes"),
    "the ODE solver failed"
  )
  expect_message(
    ll <- DAISIE:::DAISIE_loglik_all_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsnoshift = 6:10, idparseq = NULL,
      pars2 = c(100, 11, 0, 2, NA, 0), datalist = Galapagos_datalist,
      methode = "lsodes", abstolint = 1e-16,
      reltolint = 1e-10),
    "set to -Inf"
  )
  expect_equal(ll, -Inf)
})

test_that("DAISIE_ML continues when the C++ solver needs too many steps", {
  skip_on_cran()
  utils::data(Galapagos_datalist, package = "DAISIE")
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  run <- function(verbose) {
    msgs <- character(0)
    # with this limit (argument max_steps) the start values can be
    # computed, but not all parameter sets that the optimizer tries
    utils::capture.output(fit <- withCallingHandlers(
      suppressWarnings(DAISIE_ML(
        datalist = Galapagos_datalist,
        initparsopt = c(2.5, 2.7, 20, 0.009, 1.01),
        ddmodel = 11, idparsopt = 1:5, parsfix = NULL, idparsfix = NULL,
        maxiter = 100, verbose = verbose, parallel = "no",
        max_steps = 5000)),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }))
    list(fit = fit, msgs = msgs)
  }
  r0 <- run(0)
  expect_true(is.data.frame(r0$fit))
  # the summary reports the failed parameter sets
  expect_true(any(grepl("The ODE solver failed for [0-9]+ parameter set",
                        r0$msgs)))
  expect_false(any(grepl("too many steps", r0$msgs)))
  # the limit is restored
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  r2 <- run(2)
  expect_true(any(grepl("too many steps", r2$msgs)))
  expect_equal(length(run(-1)$msgs), 0)
  expect_error(DAISIE_ML(datalist = Galapagos_datalist,
                         initparsopt = c(2.5, 2.7, 20, 0.009, 1.01),
                         ddmodel = 11, idparsopt = 1:5, parsfix = NULL,
                         idparsfix = NULL, max_steps = 0),
               "max_steps must be")
})

test_that("DAISIE_CS_max_steps sets and returns the limit", {
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  expect_equal(DAISIE_CS_max_steps(1234), 1234)
  expect_equal(DAISIE_CS_max_steps(), 1234)
  expect_equal(DAISIE_CS_max_steps(-1), 1e6)
  expect_equal(DAISIE_CS_max_steps(), 1e6)
})

test_that("a failed integration on a parallel worker gives -Inf, and the workers stay in use", {
  skip_on_cran()
  skip_on_covr()
  utils::data(Galapagos_datalist, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  trpars <- pars1 / (1 + pars1)
  cl <- DAISIE_parallel_start(cpus = 2)
  on.exit({
    DAISIE_parallel_stop()
    DAISIE_CS_max_steps(-1)
  })
  # the limit of this session is used by the workers, which compute all
  # clades
  DAISIE_CS_max_steps(200)
  expect_error(DAISIE_loglik_all(pars1, c(100, 11, 0, 0), Galapagos_datalist),
               "too many steps")
  expect_equal(unlist(parallel::clusterCall(cl, DAISIE::DAISIE_CS_max_steps)),
               c(200, 200))
  expect_message(
    ll <- DAISIE:::DAISIE_loglik_all_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsnoshift = 6:10, idparseq = NULL,
      pars2 = c(100, 11, 0, 2, NA, 0), datalist = Galapagos_datalist,
      methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16, reltolint = 1e-10),
    "too many steps"
  )
  expect_equal(ll, -Inf)
  expect_false(isTRUE(DAISIE:::.DAISIE_parallel$failed))
  expect_false(is.null(DAISIE:::.DAISIE_parallel$cl))
  DAISIE_CS_max_steps(-1)
  expect_true(is.finite(DAISIE_loglik_all(pars1, c(100, 11, 0, 0),
                                          Galapagos_datalist)))
  expect_equal(unlist(parallel::clusterCall(cl, DAISIE::DAISIE_CS_max_steps)),
               c(1e6, 1e6))
})
