# With a maximum colonization time the colonization time is unknown, so the
# likelihood of an endemic clade with a maximum colonization time (stac 6, 7)
# equals the likelihood of the same clade with a known colonization time
# (stac 2, 3) integrated over the colonization time, from the first branching
# time to the maximum colonization time. With diversity-dependent cladogenesis
# this detects a wrong number of species (k1) in the cladogenesis rate at the
# first branching point.
test_that("stac 6 and 7 equal stac 2 and 3 integrated over the colonization time", {
  testthat::skip_on_cran()
  pars1 <- c(0.9, 0.3, 6, 0.25, 0.8)
  loglik <- function(brts, stac, dd_recolonization) {
    DAISIE_loglik_CS_M1(
      pars1 = pars1,
      pars2 = c(10, 11, 0, 0),
      brts = brts,
      stac = stac,
      missnumspec = 0,
      methode = "odeint::runge_kutta_cash_karp54",
      abstolint = 1e-16,
      reltolint = 1e-12,
      verbose = FALSE,
      CS_version = list(model = 1, function_to_optimize = "DAISIE",
                        sampling = "n",
                        dd_recolonization = dd_recolonization)
    )
  }
  for (dd_recolonization in c(FALSE, TRUE)) {
    # maximum colonization time younger than and equal to the island age
    for (brts in list(c(5, 3, 2), c(5, 5, 2, 1))) {
      for (stac in c(6, 7)) {
        known <- function(tc) {
          exp(loglik(c(brts[1], tc, brts[-(1:2)]), stac - 4, dd_recolonization))
        }
        integral <- stats::integrate(Vectorize(known), lower = brts[3],
                                     upper = brts[2], rel.tol = 1e-10)$value
        testthat::expect_equal(
          loglik(brts, stac, dd_recolonization), log(integral),
          tolerance = 1e-8,
          info = paste("stac", stac, "brts", paste(brts, collapse = " "),
                       "dd_recolonization", dd_recolonization)
        )
      }
    }
  }
})

test_that("rate-shift likelihood without a shift equals DAISIE_loglik_CS_M1 for stac 6 to 9", {
  testthat::skip_on_cran()
  pars1 <- c(0.9, 0.3, 6, 0.25, 0.8)
  for (dd_recolonization in c(FALSE, TRUE)) {
    for (stac in 6:9) {
      brts <- if (stac %in% c(6, 7)) c(5, 5, 2.5, 1) else c(5, 5, 2)
      no_shift <- DAISIE_loglik_CS_M1(
        pars1 = pars1, pars2 = c(10, 11, 0, 0), brts = brts, stac = stac,
        missnumspec = 0, methode = "odeint::runge_kutta_cash_karp54",
        abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE,
        CS_version = list(model = 1, function_to_optimize = "DAISIE",
                          sampling = "n",
                          dd_recolonization = dd_recolonization)
      )
      with_shift <- DAISIE_loglik_CS_shift(
        pars1 = c(pars1, pars1), pars2 = c(10, 11, 0, 0), brts = brts,
        stac = stac, missnumspec = 0, methode = "lsodes", abstolint = 1e-16,
        reltolint = 1e-12, verbose = FALSE, tshift = 2.5,
        dd_recolonization = dd_recolonization
      )
      testthat::expect_equal(with_shift, no_shift, tolerance = 1e-8,
                             info = paste("stac", stac, "dd_recolonization",
                                          dd_recolonization))
    }
  }
})
