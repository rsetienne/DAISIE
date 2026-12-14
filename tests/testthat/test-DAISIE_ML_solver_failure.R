# A failed integration of the likelihood equations gives the loglikelihood
# -Inf inside a maximum likelihood optimization (the optimizer moves away from
# such parameters), instead of stopping the optimization with an error.

test_that("DAISIE_loglik_for_optimizer gives -Inf for a failed integration only", {
  expect_equal(DAISIE:::DAISIE_loglik_for_optimizer(-12.5), -12.5)
  for (msg in c("cpp_daisie_cs_runmod: too many steps",
                "Max number of iterations exceeded (500). A new step size was not found.",
                "daisie_stiff: step size underflow in rosenbrock4",
                "DAISIE_A likelihood: maximum number of integration steps reached",
                "the ODE solver failed: deSolve stopped at t = 1 instead of t = 2")) {
    expect_message(
      ll <- DAISIE:::DAISIE_loglik_for_optimizer(stop(msg)),
      "set to -Inf"
    )
    expect_equal(ll, -Inf)
  }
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
      pars2 = c(100, 11, 0, 0, NA, 0), datalist = Galapagos_datalist,
      methode = "lsodes", abstolint = 1e-16,
      reltolint = 1e-10),
    "set to -Inf"
  )
  expect_equal(ll, -Inf)
})

test_that("DAISIE_ML continues when the C++ solver needs too many steps", {
  skip_on_cran()
  utils::data(Galapagos_datalist, package = "DAISIE")
  # with this limit the start values can be computed, but not all parameter
  # sets that the optimizer tries
  DAISIE_CS_max_steps(5000)
  on.exit(DAISIE_CS_max_steps(-1))
  msgs <- character(0)
  fit <- withCallingHandlers(
    suppressWarnings(DAISIE_ML(
      datalist = Galapagos_datalist,
      initparsopt = c(2.5, 2.7, 20, 0.009, 1.01),
      ddmodel = 11, idparsopt = 1:5, parsfix = NULL, idparsfix = NULL,
      maxiter = 100, verbose = 0)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_true(is.data.frame(fit))
  expect_true(any(grepl("too many steps", msgs)))
})

test_that("a failed integration on a parallel worker gives -Inf, and the workers stay in use", {
  skip_on_cran()
  skip_on_covr()
  utils::data(Galapagos_datalist, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  trpars <- pars1 / (1 + pars1)
  cl <- DAISIE_parallel_start(cpus = 2)
  on.exit(DAISIE_parallel_stop())
  # the limit of the workers, not of this session
  parallel::clusterCall(cl, DAISIE::DAISIE_CS_max_steps, 200)
  expect_error(DAISIE_loglik_all(pars1, c(100, 11, 0, 0), Galapagos_datalist),
               "too many steps")
  expect_message(
    ll <- DAISIE:::DAISIE_loglik_all_choosepar(
      trparsopt = trpars, trparsfix = numeric(0), idparsopt = 1:5,
      idparsfix = NULL, idparsnoshift = 6:10, idparseq = NULL,
      pars2 = c(100, 11, 0, 0, NA, 0), datalist = Galapagos_datalist,
      methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16, reltolint = 1e-10),
    "too many steps"
  )
  expect_equal(ll, -Inf)
  expect_false(isTRUE(DAISIE:::.DAISIE_parallel$failed))
  expect_false(is.null(DAISIE:::.DAISIE_parallel$cl))
  parallel::clusterCall(cl, DAISIE::DAISIE_CS_max_steps, -1)
  expect_true(is.finite(DAISIE_loglik_all(pars1, c(100, 11, 0, 0),
                                          Galapagos_datalist)))
})
