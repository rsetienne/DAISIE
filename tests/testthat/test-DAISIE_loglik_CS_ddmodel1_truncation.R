# With ddmodel 1 only cladogenesis declines with diversity; colonization and
# anagenesis do not, so the mainland species can recolonize and become endemic
# again any number of times and a clade can have more than K species that are
# not in the data. The state space must therefore not be truncated at K. With
# a high colonization and anagenesis rate and a small K this matters a lot.
# Reference values from an independent implementation of the equations
# (matrix exponentials of the transcribed right-hand sides, 20 states).
test_that("ddmodel 1 is not truncated at K", {
  testthat::skip_on_cran()
  pars1 <- c(0.5, 0.3, 3, 1, 1.5)
  reference <- list(
    list(brts = 10, stac = 0, loglik = -3.04715956),
    list(brts = c(10, 3, 2), stac = 2, loglik = -6.53733085),
    list(brts = c(10, 10), stac = 5, loglik = -2.13193651),
    list(brts = c(10, 3), stac = 4, loglik = -10.07028913)
  )
  for (ref in reference) {
    loglik <- DAISIE_loglik_CS_M1(
      pars1 = pars1, pars2 = c(20, 1, 0, 0), brts = ref$brts, stac = ref$stac,
      missnumspec = 0, methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE
    )
    testthat::expect_equal(loglik, ref$loglik, tolerance = 1e-8,
                           info = paste("stac", ref$stac))
    loglik_shift <- DAISIE_loglik_CS_shift(
      pars1 = c(pars1, pars1), pars2 = c(20, 1, 0, 0), brts = ref$brts,
      stac = ref$stac, missnumspec = 0, methode = "lsodes",
      abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE, tshift = 2.5
    )
    testthat::expect_equal(loglik_shift, ref$loglik, tolerance = 1e-8,
                           info = paste("shift, stac", ref$stac))
  }
})
