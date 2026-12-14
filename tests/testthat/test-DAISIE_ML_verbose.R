# The output of the maximum likelihood functions (argument verbose) has the
# same levels for all of them; each level includes the lower levels:
# -1 nothing, 0 settings, initial loglikelihood and estimates, 1 iterations
# of the optimizer, 2 each likelihood evaluation, 3 details per clade.

run_ml <- function(verbose, optimmethod = "simplex", maxiter = 1000) {
  utils::data(Galapagos_datalist, package = "DAISIE")
  msgs <- character(0)
  out <- utils::capture.output(fit <- withCallingHandlers(
    suppressWarnings(DAISIE_ML(
      datalist = Galapagos_datalist[1:4],
      initparsopt = c(2.5, 2.7), idparsopt = 1:2,
      parsfix = c(Inf, 0.009, 1.01), idparsfix = 3:5, ddmodel = 0,
      optimmethod = optimmethod, maxiter = maxiter, verbose = verbose,
      parallel = "no")),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  list(fit = fit, out = out, msgs = unlist(strsplit(paste(msgs, collapse = ""),
                                                    "\n")))
}

test_that("verbose levels of DAISIE_ML", {
  skip_on_cran()
  # -1: nothing
  r <- run_ml(-1)
  expect_equal(length(r$out), 0)
  expect_equal(length(r$msgs), 0)
  expect_equal(r$fit$conv, 0)
  # 0: settings, initial loglikelihood and estimates; nothing per iteration
  r0 <- run_ml(0)
  expect_equal(length(r0$out), 0)
  expect_true("You are optimizing: lambda_c mu" %in% r0$msgs)
  expect_true("You are fixing: K gamma lambda_a" %in% r0$msgs)
  expect_true(any(grepl("^The loglikelihood for the initial parameter values",
                        r0$msgs)))
  expect_true(any(grepl(paste0("^Maximum likelihood parameter estimates: ",
                               "lambda_c = [0-9.]+, mu = [0-9.]+, K = Inf"),
                        r0$msgs)))
  expect_false(any(grepl(": loglik = ", r0$msgs)))
  expect_equal(r0$fit, r$fit)
  # FALSE is -1, TRUE is 1
  expect_equal(DAISIE:::DAISIE_verbose_level(FALSE), -1)
  expect_equal(DAISIE:::DAISIE_verbose_level(TRUE), 1)
  expect_equal(DAISIE:::DAISIE_verbose_level(2), 2)
  expect_error(DAISIE:::DAISIE_verbose_level("yes"), "verbose must be")
  # 1: the iterations of the optimizer
  r1 <- run_ml(1, maxiter = 10)
  expect_true(any(grepl("initial *$", r1$out)))
  expect_false(any(grepl(": loglik = ", r1$msgs)))
  # subplex has no iterations of its own: a line for each improvement
  r1s <- run_ml(1, optimmethod = "subplex")
  expect_true(any(grepl("^Best so far: lambda_c = ", r1s$msgs)))
  expect_equal(r1s$fit$conv, 0)
  # 2: each likelihood evaluation
  r2 <- run_ml(2, maxiter = 5)
  evals <- grep("^lambda_c = [0-9.e+-]+, mu = [0-9.e+-]+: loglik = ", r2$msgs)
  expect_true(length(evals) >= 5)
  expect_true(any(grepl("(best so far)", r2$msgs[evals], fixed = TRUE)))
  expect_false(any(grepl("Status of colonist", r2$msgs)))
  # 3: the loglikelihood of each clade and of the island
  r3 <- run_ml(3, maxiter = 2)
  expect_true(any(grepl("^Status of colonist: ", r3$msgs)))
  expect_true(any(grepl("^Island: lambda\\^c = ", r3$msgs)))
})

test_that("the loglikelihoods of the clades are printed with parallel computation", {
  skip_on_cran()
  skip_on_covr()
  utils::data(Galapagos_datalist, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  cl <- DAISIE_parallel_start(cpus = 2)
  on.exit(DAISIE_parallel_stop())
  msgs <- testthat::capture_messages(
    ll <- DAISIE_loglik_all(pars1, c(100, 11, 0, 3), Galapagos_datalist))
  expect_equal(sum(grepl("^Status of colonist", msgs)),
               length(Galapagos_datalist) - 1)
  expect_equal(sum(grepl("^Island: ", msgs)), 1)
  expect_silent(DAISIE_loglik_all(pars1, c(100, 11, 0, 2), Galapagos_datalist))
})

test_that("names of the parameters in the output", {
  expect_equal(
    DAISIE:::DAISIE_idparsmat_names(rbind(c(1, 2, 3, 4, 5), c(1, 2, 3, 6, 7))),
    c("lambda_c", "mu", "K", "gamma[1]", "lambda_a[1]", "gamma[2]",
      "lambda_a[2]"))
  idl <- list(c(1, 1), c(2, 3), c(4, 4), c(5, 5),
              matrix(c(9, 7, 6, 9), 2, 2,
                     dimnames = list(c("0", "1"), c("0", "1"))),
              matrix(8, 2, 2))
  nm <- DAISIE:::TRAISIE_par_names(idl)
  expect_equal(unname(nm[c("1", "2", "3", "6", "7", "8", "9")]),
               c("lambda_c", "mu[1]", "mu[2]", "q[0->1]", "q[1->0]", "p",
                 "q[0->0,1->1]"))
})
