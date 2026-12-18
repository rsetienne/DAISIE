# Output of the loglikelihood functions at verbose = 3 (the loglikelihood of
# each clade and of the island), their messages about numerical problems,
# and small helpers of the likelihood computation

test_that("loglikelihoods of the clades and the island at verbose = 3", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  utils::data(Galapagos_datalist_2types, package = "DAISIE")
  pars1 <- c(2.5, 2.7, 20, 0.009, 1.01)
  out <- testthat::capture_messages(
    ll <- DAISIE_loglik_all(pars1, c(30, 11, 0, 3), Galapagos_datalist,
                            methode = "lsodes"))
  expect_true(any(grepl("lambda\\^c", out)))
  expect_equal(ll, DAISIE_loglik_all(pars1, c(30, 11, 0, 0),
                                     Galapagos_datalist, methode = "lsodes"))
  # a clade with more species than K: the loglikelihood is -Inf and the
  # clades after it are not computed (and not printed)
  expect_warning(out <- testthat::capture_messages(
    ll <- DAISIE_loglik_all(c(2.5, 2.7, 5, 0.009, 1.01), c(30, 11, 0, 3),
                            Galapagos_datalist, methode = "lsodes")),
    "K is incompatible")
  expect_equal(ll, -Inf)
  # a clade whose loglikelihood cannot be computed (all its species go
  # extinct at once): the island loglikelihood is -Inf, and the clades after
  # it are not computed
  out <- testthat::capture_messages(
    ll <- DAISIE_loglik_all(c(0.5, 300, Inf, 0.009, 0.5), c(30, 0, 0, 3),
                            Galapagos_datalist, methode = "lsodes"))
  expect_equal(ll, -Inf)
  expect_true(any(grepl("Numerical issues", out)))
  expect_lt(sum(grepl("Status of colonist", out)), length(Galapagos_datalist) - 1)
  # two types of species: eleven parameters
  pars1_2 <- c(0.2, 0.1, Inf, 0.001, 0.3, 0.2, 0.1, Inf, 0.001, 0.3, 0.163)
  out <- testthat::capture_messages(
    ll2 <- DAISIE_loglik_all(pars1_2, c(30, 0, 0, 3),
                             Galapagos_datalist_2types, methode = "lsodes"))
  expect_true(any(grepl("prop_type2", out)))
  expect_true(is.finite(ll2))
  # the time-dependent model: seven parameters (and the area parameters)
  dl <- list(
    list(island_age = 5, not_present = 10),
    list(colonist_name = "a", branching_times = c(5, 2), stac = 2,
         missing_species = 0, type1or2 = 1)
  )
  pars14 <- c(0.5, 0.3, 5, 0.4, 0.5, 0.3, 1.2, 2, 1, 0.3, 10, 0, 0, 0)
  out <- testthat::capture_messages(
    ll_t <- DAISIE_loglik_all(pars1 = pars14, pars2 = c(20, 11, 0, 3, 1, 0),
                              datalist = dl,
                              methode = "odeint::runge_kutta_dopri5"))
  expect_true(any(grepl("\\bx\\b", out)))
  expect_true(is.finite(ll_t))
})

test_that("DAISIE_DE and shift models print their loglikelihoods at verbose = 3", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  out <- testthat::capture_messages(
    ll <- DAISIE_DE_loglik_CS(pars1 = c(2.5, 2.7, 2.7, 0.009, 1.01),
                              pars2 = c(30, 0, 0, 3),
                              datalist = Galapagos_datalist))
  expect_true(any(grepl("mu_NE", out)))
  expect_true(is.finite(ll))
  out <- testthat::capture_messages(
    ll <- DAISIE_SR_loglik_CS(
      pars1 = c(2.5, 2.7, 20, 0.009, 1.01, 2.6, 2.7, 20, 0.009, 1.01, 1),
      pars2 = c(30, 11, 0, 3), datalist = Galapagos_datalist,
      methode = "lsodes"))
  expect_true(length(out) >= length(Galapagos_datalist) - 1)
  expect_true(is.finite(ll))
})

test_that("checkprobs: numerical problems give -Inf", {
  expect_message(
    r <- DAISIE:::checkprobs(lv = 2, loglik = -1, probs = c(NA, 0.5, 0.2),
                             verbose = 3),
    "Numerical issues")
  expect_equal(r[[1]], -Inf)
  expect_message(
    r <- DAISIE:::checkprobs(lv = 2, loglik = -1, probs = c(0, -1, 0.2),
                             verbose = 3),
    "Numerical issues")
  expect_equal(r[[1]], -Inf)
  expect_silent(
    r <- DAISIE:::checkprobs(lv = 2, loglik = -1, probs = c(0.2, 0.3, 0.5),
                             verbose = 3))
  expect_equal(r[[1]], -1 + log(0.5))
})

test_that("logcondprob: approximations when the probability of no colonization is 1", {
  expect_message(
    lc <- DAISIE:::logcondprob(numcolmin = 1, numimm = 10, logp0 = -1e-20,
                               verbose = 3),
    "An approximation of logcond")
  expect_equal(lc, log(10) - 20 * log(10), tolerance = 1e-6)
  msgs <- testthat::capture_messages(
    lc2 <- DAISIE:::logcondprob(numcolmin = 1, numimm = c(5, 5),
                                logp0 = c(-1e-20, -1e-20), verbose = 3))
  expect_true(any(grepl("changed to 2", msgs)))
  expect_true(any(grepl("simple approximation", msgs)))
  expect_true(is.finite(lc2))
  expect_silent(DAISIE:::logcondprob(numcolmin = 1, numimm = 10,
                                     logp0 = log(0.5), verbose = 3))
})

test_that("island-wide likelihood: conditioning on an impossible event", {
  dl <- list(list(island_age = 2, not_present = 1),
             list(colonist_name = "x", branching_times = c(2, 0.7), stac = 4,
                  missing_species = 0))
  # without colonization the probability of an empty island is 1
  for (rhs in c("tables", "direct")) {
    methode <- if (rhs == "direct") "odeint::runge_kutta_cash_karp54" else
      "ode45"
    expect_message(
      ll <- DAISIE_loglik_IW(pars1 = c(0.6, 0.5, 3, 0, 0.5),
                             pars2 = c(30, 11, 1, 0), datalist = dl,
                             methode = methode, verbose = TRUE, rhs = rhs),
      "probability of extinction of 1")
    expect_equal(ll, -Inf)
  }
})

test_that("DAISIE_ode_FORTRAN gives the same result as DAISIE_ode_cs", {
  lx <- 20
  initprobs <- c(0, 1, rep(0, 2 * lx - 1))
  # lambda^c, mu, K, gamma, lambda^a, kk, ddep
  parsvec <- DAISIE:::DAISIE_loglik_rhs_precomp(
    pars = c(0.5, 0.3, 10, 0.1, 0.2, 0, 11), lx = lx)
  args <- list(initprobs = initprobs, tvec = c(-2, -1),
               parsvec = parsvec, atol = 1e-12, rtol = 1e-10,
               methode = "lsodes")
  # DAISIE_ode_FORTRAN() returns the times and the first row as well
  full <- do.call(DAISIE:::DAISIE_ode_FORTRAN, args)
  expect_equal(unname(full[-1, -1]),
               unname(do.call(DAISIE:::DAISIE_ode_cs, args)))
  expect_equal(unname(full[1, -1]), initprobs)
})

test_that("a parallel worker returns the error of a likelihood unit", {
  units <- list(list(fun = "unknown", args = list()))
  res <- DAISIE:::DAISIE_parallel_worker(units, max_steps = 1e6)
  expect_match(res$error, "Unknown type of likelihood unit")
  expect_equal(DAISIE_CS_max_steps(), 1e6)
  utils::data(Galapagos_datalist, package = "DAISIE")
  plan <- DAISIE:::DAISIE_loglik_CS_plan(
    pars1 = c(2.5, 2.7, 20, 0.009, 1.01), pars2 = c(30, 11, 0, 0),
    datalist = Galapagos_datalist)
  res <- DAISIE:::DAISIE_parallel_worker(plan$units[1:3])
  expect_null(res$error)
  expect_equal(length(res$loglik), 3)
  expect_true(all(is.finite(res$loglik)))
})
