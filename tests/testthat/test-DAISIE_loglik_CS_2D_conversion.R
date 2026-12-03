# With a maximum colonization time younger than the island age the exact
# two-dimensional system is converted to the one-dimensional system at the
# minimum colonization time. With a small K the truncated edge of the state
# space matters. Reference values from an independent implementation of the
# equations (matrix exponentials of the transcribed right-hand sides, same
# truncation lx = ceiling(K) + 1), with diversity-dependent recolonization as
# in those equations.
test_that("conversion of the 2D system at the minimum colonization time", {
  testthat::skip_on_cran()
  reference <- list(
    list(K = 2.5, loglik = -2.55396560),
    list(K = 3, loglik = -2.66474070),
    list(K = 4, loglik = -2.83782040)
  )
  for (ref in reference) {
    loglik <- DAISIE_loglik_CS_M1(
      pars1 = c(0.9, 0.3, ref$K, 0.25, 0.8),
      pars2 = c(40, 11, 0, 0),
      brts = c(5, 3, 1),
      stac = 9,
      missnumspec = 0,
      methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16,
      reltolint = 1e-12,
      verbose = FALSE,
      CS_version = list(model = 1, function_to_optimize = "DAISIE",
                        sampling = "n", dd_recolonization = TRUE)
    )
    testthat::expect_equal(loglik, ref$loglik, tolerance = 1e-8,
                           info = paste("K =", ref$K))
  }
})
