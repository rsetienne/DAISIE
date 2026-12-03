# The rate-shift likelihood DAISIE_SR_loglik_CS_M1() must treat a maximum
# colonization time (stac 1, 5 to 9) as DAISIE_loglik_CS_M1() does: without a
# shift (the same parameters before and after it) the two must agree, and with
# a shift the likelihood of an unknown colonization time must equal the
# likelihood with a known colonization time integrated over its window.
test_that("SR likelihood without a shift equals DAISIE_loglik_CS_M1 for stac 0 to 9", {
  testthat::skip_on_cran()
  cases <- list(
    list(stac = 1, brts = c(5, 3)), list(stac = 5, brts = c(5, 3)),
    list(stac = 1, brts = c(5, 5)), list(stac = 5, brts = c(5, 5)),
    list(stac = 6, brts = c(5, 5, 2)), list(stac = 6, brts = c(5, 3, 2)),
    list(stac = 7, brts = c(5, 5, 2.5, 1)), list(stac = 7, brts = c(5, 3, 2)),
    list(stac = 8, brts = c(5, 5, 2)), list(stac = 8, brts = c(5, 3, 1)),
    list(stac = 9, brts = c(5, 5, 2)), list(stac = 9, brts = c(5, 3, 1)),
    list(stac = 2, brts = c(5, 3, 2)), list(stac = 4, brts = c(5, 3))
  )
  for (model in list(list(pars = c(0.6, 0.3, Inf, 0.25, 0.8), ddmodel = 0, lx = 12),
                     list(pars = c(0.9, 0.3, 6, 0.25, 0.8), ddmodel = 11, lx = 10))) {
    for (cs in cases) {
      loglik_m1 <- DAISIE_loglik_CS_M1(
        pars1 = model$pars, pars2 = c(model$lx, model$ddmodel, 0, 0),
        brts = cs$brts, stac = cs$stac, missnumspec = 0, methode = "lsodes",
        abstolint = 1e-16, reltolint = 1e-12, verbose = FALSE
      )
      # the shift time (2.5) coincides with a branching time in one case
      loglik_sr <- DAISIE_SR_loglik_CS_M1(
        pars1 = c(model$pars, model$pars, 2.5),
        pars2 = c(model$lx, model$ddmodel, 0, 0),
        brts = cs$brts, stac = cs$stac, missnumspec = 0, methode = "lsodes",
        abstolint = 1e-16, reltolint = 1e-12
      )
      testthat::expect_equal(loglik_sr, loglik_m1, tolerance = 1e-8,
                             info = paste("ddmodel", model$ddmodel, "stac",
                                          cs$stac, "brts",
                                          paste(cs$brts, collapse = " ")))
    }
  }
})

test_that("SR likelihood with a shift: unknown colonization time is the integral over the window", {
  testthat::skip_on_cran()
  pars1 <- c(0.9, 0.3, 6, 0.25, 0.8, 0.5, 0.2, 8, 0.4, 0.6, 2.5)
  loglik <- function(brts, stac) {
    DAISIE_SR_loglik_CS_M1(
      pars1 = pars1, pars2 = c(10, 11, 0, 0), brts = brts, stac = stac,
      missnumspec = 0, methode = "lsodes", abstolint = 1e-16,
      reltolint = 1e-12
    )
  }
  # endemic clade, maximum colonization time 5 (island age), first branching 1
  known <- function(tc) exp(loglik(c(5, tc, 1), 2))
  integral <- stats::integrate(Vectorize(known), lower = 1, upper = 5,
                               rel.tol = 1e-10)$value
  testthat::expect_equal(loglik(c(5, 5, 1), 6), log(integral), tolerance = 1e-8)
  # endemic singleton, maximum colonization time 4, minimum 1
  known <- function(tc) exp(loglik(c(5, tc), 2))
  integral <- stats::integrate(Vectorize(known), lower = 1, upper = 4,
                               rel.tol = 1e-10)$value
  testthat::expect_equal(loglik(c(5, 4, 1), 9), log(integral), tolerance = 1e-8)
})
