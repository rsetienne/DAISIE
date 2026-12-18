# With ddmodel 3 extinction depends on the number of species, so the index of
# the extinction rate matters in every term. Reference values from an
# independent implementation of the equations (matrix exponentials of the
# transcribed right-hand sides, not using DAISIE code). The C++ (odeint),
# Fortran (lsodes) and R (deSolve_R) right-hand sides are all checked.
test_that("ddmodel 3 likelihood agrees with reference values for all solvers", {
  testthat::skip_on_cran()
  pars1 <- c(0.5, 0.3, 6, 0.25, 0.8)
  reference <- list(
    list(brts = 5, stac = 0, loglik = -0.72424803),
    list(brts = c(5, 3, 2), stac = 2, loglik = -5.60131767),
    list(brts = c(5, 3, 2), stac = 3, loglik = -7.48820971),
    list(brts = c(5, 3), stac = 4, loglik = -7.22912174),
    list(brts = c(5, 5, 2), stac = 6, loglik = -4.59828907)
  )
  for (methode in c("odeint::runge_kutta_cash_karp54", "lsodes",
                    "deSolve_R::lsoda")) {
    for (ref in reference) {
      loglik <- DAISIE_loglik_CS_M1(
        pars1 = pars1,
        pars2 = c(12, 3, 0, 0),
        brts = ref$brts,
        stac = ref$stac,
        missnumspec = 0,
        methode = methode,
        abstolint = 1e-16,
        reltolint = 1e-12,
        verbose = FALSE
      )
      testthat::expect_equal(loglik, ref$loglik, tolerance = 1e-8,
                             info = paste(methode, "stac", ref$stac))
    }
  }
})
