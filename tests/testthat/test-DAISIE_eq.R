# DAISIE_eq(): parameters for which the island is at equilibrium (eqmodel
# of DAISIE_ML()). The tests check the equilibrium of the deterministic
# model for the total number of species N and the numbers of endemic (E) and
# non-endemic (I) species, with M mainland species:
#   dN/dt = gamma (M - N) + (lambda^c - mu) N
#   dI/dt = gamma (M - I) - (mu + lambda^a + lambda^c) I
#   dE/dt = (lambda^a + 2 lambda^c) I + (lambda^c - mu) E

eq_numbers <- function() {
  utils::data(Galapagos_datalist, package = "DAISIE")
  datalist <- Galapagos_datalist
  MN <- DAISIE:::calcMN(datalist, c(2.5, 2.7, Inf, 0.009, 1.01))
  I <- sum(unlist(lapply(datalist, DAISIE:::countimmi)))
  list(datalist = datalist, M = MN[1], N = MN[2], I = I)
}

eq_pars2 <- function(eqmodel, x_E = 0.95, x_I = 0.98) {
  # res, ddmodel, cond, verbose, eqmodel, tol (3), maxiter, x_E, x_I
  c(100, 0, 0, 0, eqmodel, 1e-4, 1e-5, 1e-7, 1000, x_E, x_I)
}

test_that("eqmodel 1: total number of species at equilibrium", {
  e <- eq_numbers()
  pars1 <- c(0.5, 2, Inf, 0.01, 0.5)
  p <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(1))
  expect_equal(p[-2], pars1[-2])
  dN <- p[4] * (e$M - e$N) + (p[1] - p[2]) * e$N
  expect_equal(dN, 0)
})

test_that("eqmodels 3, 4 and 5: endemics and/or non-endemics at equilibrium", {
  e <- eq_numbers()
  E <- e$N - e$I
  pars1 <- c(0.5, 2, Inf, 0.01, 0.5)
  dI <- function(p) p[4] * (e$M - e$I) - (p[2] + p[5] + p[1]) * e$I
  dE <- function(p) (p[5] + 2 * p[1]) * e$I + (p[1] - p[2]) * E
  p3 <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(3))
  expect_equal(p3[-2], pars1[-2])
  expect_equal(dE(p3), 0)
  p4 <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(4))
  expect_equal(p4[-4], pars1[-4])
  expect_equal(dI(p4), 0)
  p5 <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(5))
  expect_equal(p5[c(1, 3, 5)], pars1[c(1, 3, 5)])
  expect_equal(dE(p5), 0)
  expect_equal(dI(p5), 0)
})

test_that("eqmodel 2: equilibrium of the total number from E and I", {
  e <- eq_numbers()
  pars1 <- c(0.5, 2, Inf, 0.01, 0.5)
  p <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(2))
  expect_equal(p[-4], pars1[-4])
  # equilibrium numbers of non-endemics and endemics
  I_eq <- p[4] * e$M / (p[4] + p[2] + p[5] + p[1])
  E_eq <- (p[5] + 2 * p[1]) * I_eq / (p[2] - p[1])
  expect_equal(I_eq + E_eq, e$N)
})

test_that("eqmodels 13 and 15: within x_E and x_I of the equilibrium", {
  e <- eq_numbers()
  age <- e$datalist[[1]]$island_age
  pars1 <- c(0.5, 2, Inf, 0.5, 0.5)
  p13 <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(13))
  expect_equal(p13[-2], pars1[-2])
  expect_equal(DAISIE:::fconstr13(p13[2], p13, x_E = 0.95, age = age), 0,
               tolerance = 1e-4)
  # gamma too small for the non-endemics to be near equilibrium
  expect_output(DAISIE:::DAISIE_eq(e$datalist, c(0.5, 2, Inf, 0.01, 0.5),
                                   eq_pars2(13, x_I = 1 - 1e-12)),
                "do not satisfy the equilibrium criterion")
  p15 <- DAISIE:::DAISIE_eq(e$datalist, pars1, eq_pars2(15))
  expect_equal(p15[c(1, 3, 5)], pars1[c(1, 3, 5)])
  expect_equal(DAISIE:::fconstr15(p15[2], p15, x_E = 0.95, x_I = 0.98,
                                  age = age), 0, tolerance = 1e-4)
  expect_equal(p15[4], -log(1 - 0.98) / age - p15[1] - p15[2] - p15[5])
})

test_that("diversity dependence in the equilibrium", {
  e <- eq_numbers()
  K <- 50
  pars1 <- c(0.5, 2, K, 0.01, 0.5)
  pars2 <- eq_pars2(1)
  pars2[2] <- 11
  p <- DAISIE:::DAISIE_eq(e$datalist, pars1, pars2)
  clado <- p[1] * (1 - e$N / K)
  immi <- p[4] * (1 - e$N / K)
  expect_equal(immi * (e$M - e$N) + (clado - p[2]) * e$N, 0)
  pars2[2] <- 21
  p <- DAISIE:::DAISIE_eq(e$datalist, pars1, pars2)
  clado <- p[1] * exp(-e$N / K)
  immi <- p[4] * exp(-e$N / K)
  expect_equal(immi * (e$M - e$N) + (clado - p[2]) * e$N, 0)
})
