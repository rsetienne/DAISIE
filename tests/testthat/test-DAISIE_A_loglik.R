# The likelihood of DAISIE_A (DAISIE_A_loglik): against DAISIE for one island
# (k = 1, clado_single = "split"), the D-E and the Q-approach against each
# other, and against the master equation of the model (helper-DAISIE_A_exact.R)
# for two islands.

DA_test_df <- function(...) data.frame(..., stringsAsFactors = FALSE)

DA_test_entry <- function(nodes, tcol, missing = character(0)) {
  list(clades = list(list(colonisation_time = tcol, nodes = nodes)),
       nonendemic_range = NA, missing = missing)
}

# one-island data with the corresponding DAISIE branching times and stac
DA_test_cases <- function(T) {
  e5 <- DA_test_df(node = 1:7, parent = c(0, 1, 1, 2, 2, 3, 3),
                   age = c(2.5, 1.2, 0.7, 0, 0, 0, 0),
                   range = c(NA, NA, NA, "1", "1", "1", "1"),
                   type = c(NA, NA, NA, "E", "E", "E", "E"),
                   species = c(NA, NA, NA, 1, 2, 3, 4))
  list(
    list(entry = DA_test_entry(DA_test_df(node = 1:3, parent = c(0, 1, 1),
                                          age = c(1.5, 0, 0),
                                          range = c(NA, "1", "1"),
                                          type = c(NA, "E", "E"),
                                          species = c(NA, 1, 2)), 2),
         brts = c(T, 2, 1.5), stac = 2, miss = 0),
    list(entry = DA_test_entry(DA_test_df(node = 1, parent = 0, age = 0,
                                          range = "1", type = "E",
                                          species = 1), 2),
         brts = c(T, 2), stac = 2, miss = 0),
    list(entry = DA_test_entry(DA_test_df(node = 1, parent = 0, age = 0,
                                          range = "1", type = "I",
                                          species = 1), 2),
         brts = c(T, 2), stac = 4, miss = 0),
    list(entry = DA_test_entry(DA_test_df(node = 1, parent = 0, age = 0,
                                          range = "1", type = "I",
                                          species = 1), NA),
         brts = c(T, T), stac = 1, miss = 0),
    list(entry = DA_test_entry(e5, 2.8), brts = c(T, 2.8, 2.5, 1.2, 0.7),
         stac = 2, miss = 0),
    list(entry = DA_test_entry(e5, 2.8, missing = c("1", "1")),
         brts = c(T, 2.8, 2.5, 1.2, 0.7), stac = 2, miss = 2)
  )
}

test_that("one island, k = 1, split: the D-E likelihood equals DAISIE_DE", {
  T <- 3
  pars <- DAISIE_A_create_pars(n_islands = 1, lac = 0.6, mu = 0.3,
                               gam = 0.05, alpha = 0.4, k = 1,
                               clado_single = "split")
  st <- DA_lik_DE_structure(DA_lik_model(pars))
  pars1 <- c(0.6, 0.3, 0.3, 0.05, 0.4)
  for (cs in DA_test_cases(T)) {
    a <- DA_lik_DE_species(cs$entry, pars, st, T, list(rtol = 1e-11))
    b <- DAISIE_DE_loglik(pars1, brts = cs$brts, missnumspec = cs$miss,
                          stac = cs$stac,
                          methode = "odeint::runge_kutta_cash_karp54")
    expect_equal(a, b, tolerance = 1e-8)
  }
  expect_equal(DA_lik_DE_species(NULL, pars, st, T, list(rtol = 1e-11)),
               DAISIE_DE_logp0(island_age = T, pars1 = pars1,
                               methode = "odeint::runge_kutta_cash_karp54"),
               tolerance = 1e-8)
})

test_that("one island, k = 1, split: the Q-approach equals DAISIE", {
  T <- 3
  for (K in c(Inf, 6)) {
    pars <- DAISIE_A_create_pars(n_islands = 1, lac = 0.6, mu = 0.3, K = K,
                                 gam = 0.05, alpha = 0.4, k = 1,
                                 clado_single = "split")
    cs_version <- create_CS_version(dd_recolonization = FALSE)
    for (cs in DA_test_cases(T)) {
      a <- DA_lik_Q_species(cs$entry, pars, T, list(res = 60))
      b <- DAISIE_loglik_CS_choice(pars1 = c(0.6, 0.3, K, 0.05, 0.4),
                                   pars2 = c(60, 11, 0, 0), brts = cs$brts,
                                   stac = cs$stac, missnumspec = cs$miss,
                                   CS_version = cs_version)
      expect_equal(a, b, tolerance = 1e-8)
    }
    a0 <- DA_lik_Q_species(NULL, pars, T, list(res = 60))
    b0 <- DAISIE_loglik_CS_choice(pars1 = c(0.6, 0.3, K, 0.05, 0.4),
                                  pars2 = c(60, 11, 0, 0), brts = T,
                                  stac = 0, missnumspec = 0,
                                  CS_version = cs_version)
    expect_equal(a0, b0, tolerance = 1e-8)
  }
})

test_that("one island, K = Inf: the D-E and the Q-approach agree", {
  T <- 2
  for (mode in c("bud", "split")) {
    pars <- DAISIE_A_create_pars(n_islands = 1, lac = 1.2, mu = 0.4,
                                 gam = 0.3, alpha = 1.5, k = 2,
                                 clado_single = mode)
    set.seed(1)
    sims <- DAISIE_A_sim(time = T, M = 15, pars = pars, replicates = 1,
                         verbose = FALSE)
    dl <- DAISIE_A_sim_to_datalist(sims[[1]], prop_unknown_colonisation = 0.5)
    expect_gt(length(dl), 2)
    a <- DAISIE_A_loglik(pars, dl, method = "DE")
    b <- DAISIE_A_loglik(pars, dl, method = "Q", control = list(res = 80))
    expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-7)
  }
})

test_that("two islands: the D-E likelihood agrees with the master equation", {
  skip_on_cran()
  T <- 1
  pars <- DAISIE_A_create_pars(n_islands = 2, lac = 0.4, mu = 0.3, gam = 0.3,
                               alpha = 0.8, k = 1, disp = 0.5)
  st <- DA_lik_DE_structure(DA_lik_model(pars))
  # the master equation with at most 3 lineages; transitions to more
  # lineages go to an absorbing state, so the exact probability of a state
  # lies between its value and that plus the probability of the absorbing
  # state
  m <- exact_model(pars)
  keys <- c("<empty>", "<sink>")
  states <- list(list(), NULL)
  index <- new.env(hash = TRUE)
  index[["<empty>"]] <- 1L
  from <- integer(0); to <- integer(0); rate <- numeric(0)
  q <- 1L
  while (q <= length(states)) {
    if (q != 2L) {
      for (tr in exact_transitions(states[[q]], m)) {
        if (length(tr$lins) > 3) {
          j <- 2L
        } else {
          cn <- exact_canonical(tr$lins)
          j <- index[[cn$key]]
          if (is.null(j)) {
            j <- length(states) + 1L
            states[[j]] <- cn$lins
            keys[j] <- cn$key
            index[[cn$key]] <- j
          }
        }
        if (j != q) {
          from <- c(from, q); to <- c(to, j); rate <- c(rate, tr$rate)
        }
      }
    }
    q <- q + 1L
  }
  ns <- length(states)
  Q <- Matrix::sparseMatrix(i = from, j = to, x = rate, dims = c(ns, ns))
  Matrix::diag(Q) <- -Matrix::rowSums(Q)
  P <- exact_distribution(list(Q = Q), T)
  lab <- vapply(seq_len(ns), function(s) {
    if (s <= 2) keys[s] else exact_summary(states[[s]])
  }, "")
  p_sink <- P[2]
  expect_lt(p_sink, 0.02)
  lik <- function(e) exp(DA_lik_DE_species(e, pars, st, T, list(rtol = 1e-11)))
  check <- function(p_chain, p_de) {
    expect_gte(p_de, p_chain - 1e-9)
    expect_lte(p_de, p_chain + p_sink + 1e-9)
  }
  check(P[1], lik(NULL))
  for (R in c("10", "01", "11")) {
    e <- DA_test_entry(DA_test_df(node = 1, parent = 0, age = 0, range = R,
                                  type = "I", species = 1), NA)
    check(sum(P[lab == paste0("I", R)]), lik(e))
  }
  # the D-E value is much closer than the bound
  e <- DA_test_entry(DA_test_df(node = 1, parent = 0, age = 0, range = "11",
                                type = "I", species = 1), NA)
  expect_lt(abs(lik(e) - sum(P[lab == "I11"])), 1e-3 * p_sink)
})

test_that("nodes: the general and the two-daughter computations agree", {
  T <- 2
  pars <- DAISIE_A_create_pars(n_islands = 3, lac = 1, mu = 0.4, gam = 0.1,
                               alpha = 1, k = 2, disp = 0.5,
                               connectivity = "line")
  set.seed(3)
  sims <- DAISIE_A_sim(time = T, M = 10, pars = pars, replicates = 1,
                       verbose = FALSE)
  dl <- DAISIE_A_sim_to_datalist(sims[[1]])
  a <- DAISIE_A_loglik(pars, dl)
  b <- DAISIE_A_loglik(pars, dl, control = list(node_generic = TRUE))
  expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-10)
  # a node with three daughters (four islands on a line: the non-endemic
  # loses island 2 and splits into three species) does not depend on the
  # order of the daughters
  pars <- DAISIE_A_create_pars(n_islands = 4, lac = 0.5, mu = 0.5, gam = 0.2,
                               alpha = 1, k = 1, disp = 1,
                               connectivity = "line")
  st <- DA_lik_DE_structure(DA_lik_model(pars))
  nd <- DA_test_df(node = 1:4, parent = c(0, 1, 1, 1),
                   age = c(0.5, 0, 0, 0),
                   range = c(NA, "0001", "1000", "0010"),
                   type = c(NA, "I", "E", "E"), species = c(NA, 1, 2, 3))
  l1 <- DA_lik_DE_species(DA_test_entry(nd, 1), pars, st, T, list())
  nd2 <- nd
  nd2$range[2:4] <- nd$range[c(3, 4, 2)]
  nd2$type[2:4] <- nd$type[c(3, 4, 2)]
  l2 <- DA_lik_DE_species(DA_test_entry(nd2, 1), pars, st, T, list())
  expect_true(is.finite(l1))
  expect_equal(l1, l2, tolerance = 1e-10)
})

test_that("DAISIE_A_loglik_size counts the configurations", {
  sz <- function(n, conn, k) {
    pars <- DAISIE_A_create_pars(n_islands = n, lac = 1, mu = 0.5, gam = 0.1,
                                 alpha = 1, k = k, disp = 0.5,
                                 connectivity = conn)
    DAISIE_A_loglik_size(pars)$equations
  }
  expect_equal(sz(1, "full", 1), 5)
  expect_equal(sz(2, "full", 2), 57)
  expect_equal(sz(3, "line", 1), 67)
  expect_equal(sz(3, "line", 2), 479)
  expect_equal(sz(3, "full", 1), 127)
  pars <- DAISIE_A_create_pars(n_islands = 3, lac = 1, mu = 0.5, gam = 0.1,
                               alpha = 1, k = 2, disp = 0.5,
                               connectivity = "full")
  expect_equal(DAISIE_A_loglik_size(pars, max_configs = 100)$equations, Inf)
})

test_that("infeasible settings are refused or warned about", {
  pars <- DAISIE_A_create_pars(n_islands = 2, lac = 1, mu = 0.5, K = 10,
                               gam = 0.1, alpha = 1, k = 1, disp = 0.5)
  dl <- list(list(island_age = 1, not_present = 10, n_islands = 2))
  expect_error(DAISIE_A_loglik(pars, dl), "DAISIE_A_NN")
  expect_error(DAISIE_A_loglik(pars, dl, method = "DE"), "K = Inf")
  pars <- DAISIE_A_create_pars(n_islands = 3, lac = 1, mu = 0.5, gam = 0.1,
                               alpha = 1, k = 1, disp = 0.5,
                               connectivity = "line")
  dl <- list(list(island_age = 1, not_present = 10, n_islands = 3))
  expect_error(DAISIE_A_loglik(pars, dl, max_equations = 50), "not feasible")
  expect_warning(DAISIE_A_loglik(pars, dl, warn_equations = 50), "slow")
  expect_error(DAISIE_A_loglik(pars, dl, method = "Q"), "one island")
})

test_that("not-present species and conditioning", {
  pars <- DAISIE_A_create_pars(n_islands = 2, lac = 1, mu = 0.5, gam = 0.1,
                               alpha = 1, k = 1, disp = 0.5)
  dl <- list(list(island_age = 1, not_present = 10, n_islands = 2))
  l1 <- DAISIE_A_loglik(pars, dl)
  dl[[1]]$not_present <- 20
  l2 <- DAISIE_A_loglik(pars, dl)
  expect_equal(as.numeric(l2), 2 * as.numeric(l1), tolerance = 1e-10)
  p0 <- exp(as.numeric(l1) / 10)
  expect_gt(p0, 0)
  expect_lt(p0, 1)
  # conditioning on at least one species: the empty archipelago has
  # likelihood p0^M / (1 - p0^M)
  lc <- DAISIE_A_loglik(pars, dl, cond = 1)
  expect_equal(as.numeric(lc), 20 * log(p0) - log1p(-p0^20),
               tolerance = 1e-8)
})

test_that("DAISIE_A_ML increases the likelihood", {
  skip_on_cran()
  pars <- DAISIE_A_create_pars(n_islands = 1, lac = 1, mu = 0.3, gam = 0.05,
                               alpha = 0.5, k = 1, clado_single = "split")
  set.seed(4)
  sims <- DAISIE_A_sim(time = 3, M = 40, pars = pars, replicates = 1,
                       verbose = FALSE)
  dl <- DAISIE_A_sim_to_datalist(sims[[1]])
  start <- DAISIE_A_create_pars(n_islands = 1, lac = 0.5, mu = 0.5,
                                gam = 0.05, alpha = 0.5, k = 1,
                                clado_single = "split")
  l0 <- as.numeric(DAISIE_A_loglik(start, dl))
  fit <- DAISIE_A_ML(dl, start, estimate = c("lac", "mu"),
                     optimpars = c(1e-3, 1e-3, 1e-5, 60))
  expect_true(all(c("lac", "mu", "loglik", "df", "conv") %in% names(fit)))
  expect_gt(fit$loglik, l0)
  check <- DA_lik_update_pars(start, c(fit$lac, fit$mu), c("lac", "mu"))
  expect_equal(as.numeric(DAISIE_A_loglik(check, dl)), fit$loglik,
               tolerance = 1e-8)
})
