one_clade_datalist <- function(brts, stac, missing_species = 0) {
  list(list(island_age = brts[1], not_present = 0),
       list(colonist_name = "a", branching_times = brts, stac = stac,
            missing_species = missing_species))
}

test_that("DAISIE_DE is accurate for non-endemic species with high anagenesis", {
  # The likelihood of a non-endemic species decays as
  # exp(-(lambda^c + mu + gamma + lambda^a) * t); without rescaling it fell
  # below the absolute tolerance of the ODE solver and the result was wrong
  # (here -42.3 instead of -85.6).
  datalist <- one_clade_datalist(c(5, 2), stac = 4)
  pars2 <- c(50, 0, 0, 0)
  for (lambda_a in c(10, 40)) {
    loglik_DE <- DAISIE_DE_loglik_CS(pars1 = c(0.3, 0.2, 0.2, 0.01, lambda_a),
                                     pars2 = pars2,
                                     datalist = datalist,
                                     abstolint = 1e-16,
                                     reltolint = 1e-12)
    # the DAISIE likelihood, with an absolute tolerance far below the
    # likelihood
    loglik_DAISIE <- DAISIE_loglik_CS(pars1 = c(0.3, 0.2, Inf, 0.01, lambda_a),
                                      pars2 = pars2,
                                      datalist = datalist,
                                      abstolint = 1e-100,
                                      reltolint = 1e-12)
    expect_equal(loglik_DE, loglik_DAISIE, tolerance = 1e-9)
  }
})

test_that("DAISIE_DE handles large endemic clades", {
  set.seed(3)
  pars1 <- c(1, 0.3, 0.3, 0.01, 0.5)
  brts_clade <- function(n) {
    c(10, 9, sort(c(8, stats::runif(n - 2, 0.01, 7.99)), decreasing = TRUE))
  }
  # moderate clade: agrees with DAISIE
  brts <- brts_clade(60)
  loglik_DE <- DAISIE_DE_loglik_CS(pars1 = pars1,
                                   pars2 = c(100, 0, 0, 0),
                                   datalist = one_clade_datalist(brts, 2),
                                   abstolint = 1e-16,
                                   reltolint = 1e-12)
  loglik_DAISIE <- DAISIE_loglik_CS(pars1 = c(1, 0.3, Inf, 0.01, 0.5),
                                    pars2 = c(100, 0, 0, 0),
                                    datalist = one_clade_datalist(brts, 2),
                                    abstolint = 1e-100,
                                    reltolint = 1e-12)
  expect_equal(loglik_DE, loglik_DAISIE, tolerance = 1e-8)

  # large clade: the likelihood is below the smallest double (it used to be
  # -Inf, and with missing species all n-sampling methods failed)
  brts <- brts_clade(300)
  loglik <- DAISIE:::DAISIE_DE_loglik(pars1 = pars1,
                                      brts = brts,
                                      missnumspec = 0,
                                      stac = 2,
                                      methode = "odeint::runge_kutta_cash_karp54",
                                      reltolint = 1e-10,
                                      abstolint = 1e-16,
                                      sampling = "n")
  expect_true(is.finite(loglik))
  expect_lt(loglik, -745)
  for (stac in c(2, 6)) {
    loglik_series <- DAISIE:::DAISIE_DE_loglik(
      pars1 = pars1, brts = brts, missnumspec = 2, stac = stac,
      methode = "odeint::runge_kutta_cash_karp54", reltolint = 1e-10,
      abstolint = 1e-16, sampling = "n", n_method = "power_series")
    loglik_cauchy <- DAISIE:::DAISIE_DE_loglik(
      pars1 = pars1, brts = brts, missnumspec = 2, stac = stac,
      methode = "odeint::runge_kutta_cash_karp54", reltolint = 1e-10,
      abstolint = 1e-16, sampling = "n", n_method = "cauchy")
    expect_true(is.finite(loglik_series))
    expect_equal(loglik_series, loglik_cauchy, tolerance = 1e-9)
  }
})

test_that("rescaled integration splits long intervals", {
  pieces <- DAISIE:::DAISIE_DE_time_pieces(c(0, 0.5, 1, 7, 7.2), max_dt = 2)
  # [0, 1] in one piece, [1, 7] split in 3, [7, 7.2] in one piece
  expect_equal(length(pieces), 5)
  expect_equal(pieces[[1]]$times, c(0, 0.5, 1))
  expect_equal(pieces[[1]]$out, 2:3)
  expect_equal(pieces[[2]]$times, c(1, 3))
  expect_true(is.na(pieces[[2]]$out))
  expect_equal(pieces[[4]]$times, c(5, 7))
  expect_equal(pieces[[4]]$out, 4)
  expect_equal(pieces[[5]]$out, 5)
  # the rescaled solution equals the unscaled one when nothing underflows
  pars1 <- c(0.5, 0.2, 0.2, 0.1, 0.3)
  init <- c(DE = 1, DM1 = 0, DM2 = 0, DM3 = 0, E = 0, DA2 = 0, DA3 = 1)
  scaled <- DAISIE:::DAISIE_DE_solve_scaled(
    interval_name = "interval3_ES", initial_conditions = init,
    time = c(0, 1, 30), parameter = pars1,
    methode = "odeint::runge_kutta_cash_karp54", atol = 1e-15, rtol = 1e-13)
  plain <- DAISIE:::DAISIE_DE_solve_branch(
    interval_func = "interval3_ES", initial_conditions = init,
    time = c(0, 1, 30), parameter = pars1,
    methode = "odeint::runge_kutta_cash_karp54", atol = 1e-15, rtol = 1e-13)
  D <- c("DE", "DM1", "DM2", "DA2")
  expect_equal(scaled$states[[3]][D] * exp(scaled$logscale[3]),
               plain[3, D], tolerance = 1e-8)
  expect_equal(scaled$states[[3]][c("DM3", "E", "DA3")],
               plain[3, c("DM3", "E", "DA3")], tolerance = 1e-8)
})
