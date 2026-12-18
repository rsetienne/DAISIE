clade <- function(name, times, stac, missing_species = 0) {
  list(colonist_name = name, branching_times = times,
       missing_species = missing_species, stac = stac, type1or2 = 1)
}
empty_island <- list(list(island_age = 2, not_present = 10))
two_clades <- c(empty_island,
                list(clade("a", c(2, 0.5), 4), clade("b", c(2, 1), 4)))

test_that("DAISIE_DE and DAISIE condition on at least cond colonists", {
  pars_DE <- c(0.4, 0.2, 0.2, 0.1, 0.5)
  loglik_DE <- vapply(0:2, function(cond) {
    DAISIE_DE_loglik_CS(pars_DE, c(50, 0, cond, 0), two_clades)
  }, numeric(1))
  p_present <- -expm1(DAISIE:::DAISIE_DE_logp0(2, pars_DE))
  # 12 mainland lineages, each present independently with p_present
  expect_equal(loglik_DE[2], loglik_DE[1] -
                 stats::pbinom(0, size = 12, prob = p_present,
                               lower.tail = FALSE, log.p = TRUE))
  expect_equal(loglik_DE[3], loglik_DE[1] -
                 stats::pbinom(1, size = 12, prob = p_present,
                               lower.tail = FALSE, log.p = TRUE))

  pars <- c(0.4, 0.2, Inf, 0.1, 0.5)
  loglik <- vapply(0:2, function(cond) {
    DAISIE_loglik_CS(pars, c(50, 0, cond, 0), two_clades)
  }, numeric(1))
  p_present <- -expm1(DAISIE:::DAISIE_loglik_CS_choice(
    pars1 = pars, pars2 = c(50, 0, 0, 0), brts = 2, stac = 0,
    missnumspec = 0))
  expect_equal(loglik[3], loglik[1] -
                 stats::pbinom(1, size = 12, prob = p_present,
                               lower.tail = FALSE, log.p = TRUE))

  # fewer colonists in the data than required by the conditioning
  expect_equal(DAISIE_loglik_CS(pars, c(50, 0, 3, 0), two_clades), -Inf)
  expect_equal(DAISIE_DE_loglik_CS(pars_DE, c(50, 0, 3, 0), two_clades), -Inf)
  expect_equal(DAISIE_loglik_CS(pars, c(50, 0, 1, 0), empty_island), -Inf)
  expect_equal(DAISIE_DE_loglik_CS(pars_DE, c(50, 0, 1, 0), empty_island),
               -Inf)
})

test_that("without immigration an empty island has likelihood 1", {
  expect_equal(DAISIE_DE_loglik_CS(c(0.4, 0.2, 0.2, 0, 0.5), c(50, 0, 0, 0),
                                   empty_island), 0)
  expect_equal(DAISIE_loglik_CS(c(0.4, 0.2, Inf, 0, 0.5), c(50, 0, 0, 0),
                                empty_island), 0)
  # and conditioning on a colonist is impossible
  expect_equal(DAISIE_DE_loglik_CS(c(0.4, 0.2, 0.2, 0, 0.5), c(50, 0, 1, 0),
                                   empty_island), -Inf)
  expect_equal(DAISIE_loglik_CS(c(0.4, 0.2, Inf, 0, 0.5), c(50, 0, 1, 0),
                                empty_island), -Inf)
})

test_that("DAISIE_DE: a recorded branching event needs cladogenesis", {
  endemic <- c(empty_island, list(clade("endemic", c(2, 1, 0.5), 2, 1)))
  pars <- c(0, 0.2, 0.2, 0.1, 0.5)
  expect_equal(DAISIE_DE_loglik_CS(pars, c(50, 0, 0, 0), endemic), -Inf)
  endemic[[2]]$missing_species <- 0
  expect_equal(DAISIE_DE_loglik_CS(pars, c(50, 0, 0, 0), endemic), -Inf)
  # for a non-endemic species with a maximum and minimum colonization time
  # (stac 8) the third time is not a branching time
  non_endemic <- c(empty_island, list(clade("ne", c(2, 1, 0.5), 8)))
  expect_true(is.finite(DAISIE_DE_loglik_CS(pars, c(50, 0, 0, 0),
                                            non_endemic)))
})

test_that("the area bounds hold with a sinusoidal sea level", {
  area_pars <- create_area_pars(1000, 500, 0.9, 10, 1, 2, 10)
  area <- function(t) DAISIE:::island_area(t, 10, area_pars, NULL, 2, 1)
  t_grid <- seq(0, 10, length.out = 5001)
  a <- vapply(t_grid, area, numeric(1))
  Amax <- DAISIE:::get_global_max_area(10, area_pars, NULL, 2, 1)
  Amin <- DAISIE:::get_global_min_area(10, area_pars, NULL, 2, 1)
  # the previous local optimization gave 563.7, below the area at time 9
  expect_gte(Amax, area(9))
  expect_gte(Amax, max(a))
  expect_lte(Amin, min(a))
  windows <- DAISIE:::get_area_windows(10, area_pars, NULL, 2, 1,
                                       Amin = Amin, Amax = Amax)
  win <- pmax(1, findInterval(t_grid, c(0, windows$end), left.open = TRUE,
                              rightmost.closed = TRUE))
  expect_true(all(a <= windows$Amax[win] * (1 + 1e-12)))
  expect_true(all(a >= windows$Amin[win] * (1 - 1e-12)))
  for (use_rcpp in c(FALSE, TRUE)) {
    set.seed(15)
    sims <- DAISIE_sim_time_dep(
      time = 10, M = 20, pars = c(0.002, 0, Inf, 0.5, 0), replicates = 1,
      area_pars = area_pars, hyper_pars = create_hyper_pars(d = 1, x = 0),
      divdepmodel = "IW", island_ontogeny = "triangle", sea_level = "sine",
      plot_sims = FALSE, verbose = FALSE, use_rcpp = use_rcpp)
    expect_length(sims, 1)
  }
})

test_that("TRAISIE: an island without colonists", {
  trait_pars <- list(immig_rate1 = 0.001, ext_rate1 = 0.1, ana_rate1 = 0.2,
                     clado_rate1 = 0.3, trans_rate1 = 0, K1 = Inf,
                     p = matrix(0, 1, 1))
  set.seed(1)
  island <- TRAISIE_sim_CS(total_time = 1, mainland = list(M1 = 1),
                           trait_pars = trait_pars, replicates = 1, cond = 0,
                           verbose = FALSE, num_observed_states = 1,
                           num_hidden_states = 1)[[1]]
  expect_length(island, 1)
  parameter <- list(0.3, 0.1, 0.001, 0.2, matrix(0, 1, 1), matrix(0, 1, 1))
  logp0 <- TRAISIE_logp0(island, parameter, num_observed_states = 1,
                         num_hidden_states = 1)
  expect_equal(TRAISIE_loglik_CS(parameter, island, num_observed_states = 1,
                                 num_hidden_states = 1, cond = 0),
               sum(logp0))
  expect_equal(TRAISIE_loglik_CS(parameter, island, num_observed_states = 1,
                                 num_hidden_states = 1, cond = 1),
               -Inf)
  # conditioning that can never be met gives an error instead of an endless
  # loop
  trait_pars$immig_rate1 <- 0
  expect_error(
    TRAISIE_sim_CS(total_time = 1, mainland = list(M1 = 1),
                   trait_pars = trait_pars, replicates = 1, cond = 1,
                   verbose = FALSE, num_observed_states = 1,
                   num_hidden_states = 1),
    "impossible")
})

test_that("DAISIE simulations stop when the conditioning cannot be met", {
  expect_error(
    DAISIE_sim_cr(time = 1, M = 5, pars = c(0.1, 0.1, Inf, 0, 0.1),
                  replicates = 1, cond = 1, plot_sims = FALSE,
                  verbose = FALSE),
    "impossible")
  expect_error(
    DAISIE_sim_cr(time = 1, M = 2, pars = c(0.1, 0.1, Inf, 0.1, 0.1),
                  replicates = 1, cond = 3, plot_sims = FALSE,
                  verbose = FALSE),
    "impossible")
  # possible with initial presence on a non-oceanic island
  set.seed(1)
  expect_silent(DAISIE_sim_cr(time = 1, M = 5, pars = c(0.1, 0.1, Inf, 0, 0.1),
                              replicates = 1, cond = 1, plot_sims = FALSE,
                              verbose = FALSE,
                              nonoceanic_pars = c(0.5, 0.5)))
})
