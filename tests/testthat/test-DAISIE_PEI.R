# The distribution of the numbers of endemic (E) and non-endemic (I)
# species of one mainland species on the island (master equation,
# DAISIE_probdist()), its marginal distributions, and the distribution of the
# number of colonizations (DAISIE_numcol())

pei_pars1 <- c(0.3, 0.4, Inf, 0.05, 0.2)

test_that("DAISIE_probdist: the probabilities sum to 1 and give the expected numbers", {
  lx <- 20
  tvec <- c(1, 3)
  y <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec)
  expect_equal(dim(y), c(3, lx * lx + 1))
  expect_equal(unname(y[, 1]), c(0, tvec))
  expect_equal(rowSums(y[, -1]), rep(1, 3), tolerance = 1e-8)
  pb <- DAISIE_convertprobdist(y)
  expect_length(pb, 4)
  expect_equal(unname(pb[[4]]), c(0, tvec))
  # the island starts empty
  expect_equal(pb[[1]][1, 1], 1)
  expected <- DAISIE_ExpEIN(tvec, pei_pars1, 1)
  for (k in 2:3) {
    expect_equal(sum(rowSums(pb[[k]]) * (0:(lx - 1))), expected$ExpE[k - 1],
                 tolerance = 1e-6)
    expect_equal(sum(colSums(pb[[k]]) * (0:(lx - 1))), expected$ExpI[k - 1],
                 tolerance = 1e-6)
  }
  # starting with one endemic species
  y1 <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec, initEI = c(1, 0))
  pb1 <- DAISIE_convertprobdist(y1)
  expected1 <- DAISIE_ExpEIN(tvec, pei_pars1, 1, initEI = c(1, 0))
  expect_equal(sum(rowSums(pb1[[3]]) * (0:(lx - 1))), expected1$ExpE[2],
               tolerance = 1e-4)
  # or with a given initial distribution
  y2 <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec,
                        initprobs = pb1[[1]])
  expect_equal(y2, y1)
})

test_that("DAISIE_margprobdist: marginal distributions of E, I and N = E + I", {
  lx <- 20
  tvec <- c(1, 3)
  y <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec)
  mp <- DAISIE_margprobdist(pei_pars1, c(lx, 1), tvec = tvec)
  expect_equal(names(mp), c("pE", "pI", "pN"))
  expect_equal(dim(mp$pN), c(3, 2 * lx - 1))
  for (k in 1:3) {
    pEI <- matrix(y[k, -1], lx, lx)
    expect_equal(mp$pE[k, ], rowSums(pEI))
    expect_equal(mp$pI[k, ], colSums(pEI))
    pN <- vapply(0:(2 * lx - 2), function(n) {
      sum(pEI[row(pEI) + col(pEI) - 2 == n])
    }, numeric(1))
    expect_equal(mp$pN[k, ], pN)
  }
  expect_equal(DAISIE_margprobdist(pei_pars1, c(lx, 1), tvec = tvec, pb = y),
               mp)
})

test_that("antidiagSums sums the antidiagonals of a matrix", {
  m <- matrix(1:6, nrow = 2)
  expect_equal(DAISIE:::antidiagSums(m), c(1, 2 + 3, 4 + 5, 6))
  m <- matrix(1:6, nrow = 3)
  expect_equal(DAISIE:::antidiagSums(m), c(1, 2 + 4, 3 + 5, 6))
})

test_that("DAISIE_numcol: the distribution of the number of colonizations", {
  lx <- 20
  tvec <- c(1, 3)
  M <- 10
  # an empty island: binomial with the probability that a mainland species
  # has descendants on the island
  nc0 <- DAISIE_numcol(pei_pars1, c(lx, M), tvec = tvec)
  y <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec)
  p_present <- 1 - y[2:3, 2]
  expect_equal(unname(nc0$expC), M * p_present)
  expect_equal(unname(nc0$pC[2, ]), stats::dbinom(0:M, M, p_present[2]))
  expect_equal(rownames(nc0$pC), as.character(tvec))
  # three species on the island at the start: two endemics and a non-endemic
  init <- list(c(1, 0), c(1, 0), c(0, 1))
  nc <- DAISIE_numcol(pei_pars1, c(lx, M), tvec = tvec, initEI = init)
  expect_equal(ncol(nc$pC), M + 1)
  expect_equal(unname(rowSums(nc$pC)), c(1, 1), tolerance = 1e-12)
  expect_equal(unname(nc$expC), unname(as.vector(nc$pC %*% (0:M))),
               tolerance = 1e-10)
  p_e <- 1 - DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec,
                             initEI = c(1, 0))[2:3, 2]
  p_i <- 1 - DAISIE_probdist(pei_pars1, c(lx, 1), tvec = tvec,
                             initEI = c(0, 1))[2:3, 2]
  expect_equal(unname(nc$expC), (M - 3) * p_present + 2 * p_e + p_i)
})

test_that("DAISIE_numcol_dist and DAISIE_KLdist", {
  skip_on_cran()
  lx <- 40
  msgs <- testthat::capture_messages(
    nd <- DAISIE:::DAISIE_numcol_dist(pei_pars1, c(lx, 10), tvec = c(1, 200)))
  expect_equal(names(nd), c("pC", "expC", "expEINtp", "expEtpapprox",
                            "expEINteq", "expEteqapprox"))
  expect_true(any(grepl("expected number of endemics", msgs)))
  # the expected number of endemics from the distribution, and the exact one
  expect_equal(nd$expEtpapprox, nd$expEINtp$ExpE, tolerance = 1e-6)
  # at a late time the island is at equilibrium
  expect_equal(nd$expEteqapprox, nd$expEINteq$ExpE, tolerance = 1e-3)
  y <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = c(1, 200))
  expect_equal(nd$expC, 10 * (1 - y[2:3, 2]))
  lx <- 20
  # Kullback-Leibler divergence of the distribution at the second time from
  # that at the first time
  msgs <- testthat::capture_messages(
    kl <- DAISIE:::DAISIE_KLdist(pei_pars1, c(lx, 1), tvec = c(1, 3)))
  y <- DAISIE_probdist(pei_pars1, c(lx, 1), tvec = c(1, 3))
  p <- pmax(y[2, -1], 0)
  q <- pmax(y[3, -1], 0)
  expect_gt(kl, 0)
  expect_equal(kl, sum(ifelse(q > 0, q * log(q / p), 0)), tolerance = 1e-8)
})

test_that("DAISIE_numcol_dist gives the distribution of the colonizations at each time", {
  lx <- 20
  tvec <- c(1, 3)
  suppressMessages(
    nd <- DAISIE:::DAISIE_numcol_dist(pei_pars1, c(lx, 10), tvec = tvec))
  expect_equal(dim(nd$pC), c(2, 11))
  expect_equal(rownames(nd$pC), as.character(tvec))
  expect_equal(unname(rowSums(nd$pC)), c(1, 1))
  expect_equal(unname(as.vector(nd$pC %*% (0:10))), nd$expC)
  # the same as DAISIE_numcol() for an empty island
  nc <- DAISIE_numcol(pei_pars1, c(lx, 10), tvec = tvec)
  expect_equal(unname(nd$pC), unname(nc$pC))
})

test_that("DAISIE_KLdist is not NaN when the solver gives tiny negative probabilities", {
  # with lx = 30 the ODE solver gives probabilities of about -1e-10
  suppressMessages(
    kl <- DAISIE:::DAISIE_KLdist(pei_pars1, c(30, 1), tvec = c(1, 3)))
  expect_false(is.nan(kl))
  suppressMessages(
    kl20 <- DAISIE:::DAISIE_KLdist(pei_pars1, c(20, 1), tvec = c(1, 3)))
  expect_equal(kl, kl20, tolerance = 1e-2)
})
