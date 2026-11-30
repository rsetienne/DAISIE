# With function_to_optimize = "DAISIE_approx" and a maximum colonization time
# younger than the island age, the approximate four-vector system is converted
# at the minimum colonization time (stac 8, 9) or the first branching time
# (stac 6, 7), where Q^1_{M,n} = Q^{M,0}_n for all n. Reference values from an
# independent implementation of these equations (matrix exponentials of the
# transcribed right-hand sides), with diversity-dependent recolonization as in
# those equations.
test_that("DAISIE_approx conversion at the minimum colonization time", {
  testthat::skip_on_cran()
  reference <- list(
    list(brts = c(5, 3, 1), stac = 8, loglik = -4.65505537),
    list(brts = c(5, 3, 1), stac = 9, loglik = -2.97160624),
    list(brts = c(5, 3, 2), stac = 6, loglik = -4.99753822),
    list(brts = c(5, 3, 2), stac = 7, loglik = -7.07419881)
  )
  for (ref in reference) {
    loglik <- DAISIE_loglik_CS_M1(
      pars1 = c(0.9, 0.3, 6, 0.25, 0.8),
      pars2 = c(10, 11, 0, 0),
      brts = ref$brts,
      stac = ref$stac,
      missnumspec = 0,
      methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16,
      reltolint = 1e-12,
      verbose = FALSE,
      CS_version = list(model = 1, function_to_optimize = "DAISIE_approx",
                        sampling = "n", dd_recolonization = TRUE)
    )
    testthat::expect_equal(loglik, ref$loglik, tolerance = 1e-8,
                           info = paste("stac", ref$stac))
  }
})
