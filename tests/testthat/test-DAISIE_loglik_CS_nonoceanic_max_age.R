# Non-oceanic island (probability_of_init_presence = pars1[6] > 0) with a
# maximum colonization time equal to the island age. A species that is present
# at the start of the island does not count as the colonist (as for a maximum
# colonization time younger than the island age), so the likelihood must be
# continuous in the maximum colonization time at the island age. Reference
# values from an independent implementation of the exact equations (matrix
# exponentials of the transcribed right-hand sides).
test_that("non-oceanic island, maximum colonization time equal to island age", {
  testthat::skip_on_cran()
  pars1 <- c(0.6, 0.3, Inf, 0.25, 0.8, 0.3)
  loglik <- function(brts, stac) {
    DAISIE_loglik_CS_M1(
      pars1 = pars1, pars2 = c(10, 0, 0, 0), brts = brts, stac = stac,
      missnumspec = 0, methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE
    )
  }
  reference <- list(
    list(brts = c(5, 5), stac = 1, loglik = -2.80753580),
    list(brts = c(5, 5), stac = 5, loglik = -2.46248043),
    list(brts = c(5, 5, 2), stac = 6, loglik = -5.06255653),
    list(brts = c(5, 5, 2), stac = 9, loglik = -3.26818886)
  )
  for (ref in reference) {
    at_island_age <- loglik(ref$brts, ref$stac)
    brts_younger <- ref$brts
    brts_younger[2] <- brts_younger[2] - 2e-5
    testthat::expect_equal(at_island_age, ref$loglik, tolerance = 1e-8,
                           info = paste("stac", ref$stac))
    testthat::expect_lt(abs(at_island_age - loglik(brts_younger, ref$stac)),
                        1e-5)
  }
})
