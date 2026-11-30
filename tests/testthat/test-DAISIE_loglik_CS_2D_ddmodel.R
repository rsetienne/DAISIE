# With a maximum colonization time younger than the island age the exact
# two-dimensional system is used. Its rates must follow ddmodel, as those of the
# other systems do. Reference values from an independent implementation of the
# equations (matrix exponentials of the transcribed right-hand sides), with
# diversity-dependent recolonization as in those equations.
test_that("the two-dimensional system follows ddmodel", {
  testthat::skip_on_cran()
  pars1 <- c(0.9, 0.3, 6, 0.25, 0.8)
  loglik <- function(pars1, ddmodel, brts, stac) {
    DAISIE_loglik_CS_M1(
      pars1 = pars1, pars2 = c(10, ddmodel, 0, 0), brts = brts, stac = stac,
      missnumspec = 0, methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE,
      CS_version = list(model = 1, function_to_optimize = "DAISIE",
                        sampling = "n", dd_recolonization = TRUE)
    )
  }
  reference <- list(
    list(ddmodel = 1, brts = c(5, 3, 1), stac = 9, loglik = -3.07718952),
    list(ddmodel = 1, brts = c(5, 3, 2), stac = 6, loglik = -5.18978863),
    list(ddmodel = 2, brts = c(5, 3, 1), stac = 9, loglik = -3.12982981),
    list(ddmodel = 2, brts = c(5, 3), stac = 1, loglik = -2.77082496),
    list(ddmodel = 21, brts = c(5, 3, 1), stac = 9, loglik = -3.08687381),
    list(ddmodel = 21, brts = c(5, 3, 2), stac = 6, loglik = -5.29442115),
    list(ddmodel = 3, brts = c(5, 3, 1), stac = 9, loglik = -3.26608261),
    list(ddmodel = 3, brts = c(5, 3), stac = 1, loglik = -2.85752281)
  )
  for (ref in reference) {
    testthat::expect_equal(
      loglik(pars1, ref$ddmodel, ref$brts, ref$stac), ref$loglik,
      tolerance = 1e-8, info = paste("ddmodel", ref$ddmodel, "stac", ref$stac)
    )
  }
  # with ddmodel 0 the value of K must not matter
  pars1_inf <- pars1
  pars1_inf[3] <- Inf
  testthat::expect_equal(loglik(pars1, 0, c(5, 3, 1), 9),
                         loglik(pars1_inf, 0, c(5, 3, 1), 9),
                         tolerance = 1e-10)
})
