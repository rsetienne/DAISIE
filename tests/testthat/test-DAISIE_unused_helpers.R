# Functions that no other function of DAISIE calls (at the moment), tested in
# their own right

test_that("quantiles of a discrete distribution, interpolated between values", {
  # values 0, 1, 2, 3 with probabilities 0.1, 0.2, 0.3, 0.4
  probdist <- rbind(0:3, c(0.1, 0.2, 0.3, 0.4))
  q <- DAISIE:::quantiles(probdist, c(0.1, 0.3, 0.45, 1))
  expect_equal(names(q), c("0.1", "0.3", "0.45", "1"))
  # a probability equal to the cumulative probability of a value gives it
  expect_equal(unname(q[c(1, 2, 4)]), c(0, 1, 3))
  # in between, linear interpolation between 1 and 2
  expect_equal(unname(q[3]), 1.5)
})

test_that("order_pars1 puts the named parameters of the ontogeny model in order", {
  pars1 <- c(lac = 1, gam = 2, laa = 3, max_area = 4, proportional_peak_t = 5,
             peak_sharpness = 6, total_island_age = 7, mu_min = 8,
             mu_max = 9, K0 = 10)
  ordered <- DAISIE:::order_pars1(pars1)
  expect_equal(names(ordered),
               c("max_area", "proportional_peak_t", "peak_sharpness",
                 "total_island_age", "lac", "mu_min", "mu_max", "K0", "gam",
                 "laa"))
  expect_equal(ordered[names(pars1)], pars1)
  # parameters without names are left as they are
  expect_equal(DAISIE:::order_pars1(1:3), 1:3)
})

test_that("remove_empty_elements removes the second element of empty islands", {
  utils::data(islands_1type_1000reps, package = "DAISIE")
  sims <- islands_1type_1000reps[1:2]
  empty <- sims[[1]]
  # no species at the present (all columns of the last row 0)
  empty[[1]]$stt_all[, -1] <- 0
  empty[[1]]$stt_all[nrow(empty[[1]]$stt_all), "Time"] <- 0
  sims[[3]] <- empty
  out <- DAISIE:::remove_empty_elements(sims)
  expect_equal(out[1:2], sims[1:2])
  expect_equal(length(out[[3]]), length(empty) - 1)
  expect_equal(out[[3]], empty[-2])
})

test_that("connected sets and components of islands (DAISIE_A)", {
  # islands 1-2 and 3-4 are connected
  adjacency <- matrix(FALSE, 4, 4)
  adjacency[1, 2] <- adjacency[2, 1] <- TRUE
  adjacency[3, 4] <- adjacency[4, 3] <- TRUE
  expect_true(DAISIE:::DAISIE_A_is_connected(c(1, 2), adjacency))
  expect_true(DAISIE:::DAISIE_A_is_connected(3, adjacency))
  expect_false(DAISIE:::DAISIE_A_is_connected(c(1, 3), adjacency))
  expect_false(DAISIE:::DAISIE_A_is_connected(1:4, adjacency))
  expect_equal(DAISIE:::DAISIE_A_components(1:4, adjacency),
               list(c(1, 2), c(3, 4)))
  expect_equal(DAISIE:::DAISIE_A_components(c(4, 1, 3), adjacency),
               list(c(3, 4), 1))
  # a line of three islands
  line <- matrix(FALSE, 3, 3)
  line[cbind(1:2, 2:3)] <- TRUE
  line[cbind(2:3, 1:2)] <- TRUE
  expect_true(DAISIE:::DAISIE_A_is_connected(1:3, line))
  expect_false(DAISIE:::DAISIE_A_is_connected(c(1, 3), line))
  expect_equal(DAISIE:::DAISIE_A_components(c(1, 3), line), list(1, 3))
})

test_that("stationary weights of the trait states (TRAISIE)", {
  # rate 2 from state 1 to 2, rate 1 back: stationary distribution 1/3, 2/3
  Q <- matrix(c(0, 1, 2, 0), 2, 2)
  expect_equal(DAISIE:::TRAISIE_use_stationary_weights(Q), c(1, 2) / 3)
  # the diagonal is ignored
  Q[1, 1] <- 5
  expect_equal(DAISIE:::TRAISIE_use_stationary_weights(Q), c(1, 2) / 3)
  # mainland weights: 20 of 120 mainland species have an unknown state and
  # are divided as the known ones (40 and 60); within an observed state the
  # hidden states get the stationary weights
  w <- DAISIE:::TRAISIE_compute_mainland_stationary_weights(
    stat_weights = c(0.5, 0, 0.3, 0.2), Mp = c(40, 60), M = 120,
    num_hidden_states = 2)
  expect_equal(w, c(0.4, 0, 0.36, 0.24))
  # without stationary information the hidden states share equally
  w0 <- DAISIE:::TRAISIE_compute_mainland_stationary_weights(
    stat_weights = c(0, 0, 0.3, 0.2), Mp = c(40, 60), M = 120,
    num_hidden_states = 2)
  expect_equal(w0, c(0.2, 0.2, 0.36, 0.24))
  expect_equal(
    DAISIE:::TRAISIE_compute_mainland_stationary_weights(
      stat_weights = c(1, 1), Mp = c(40, 60), M = 120, num_hidden_states = 1),
    DAISIE:::TRAISIE_compute_mainland_weights(Mp = c(40, 60), M = 120,
                                              num_hidden_states = 1))
  # weights from the likelihoods: per observed state in proportion to the
  # known mainland species, plus the species of unknown state in proportion
  # to the likelihoods
  lk <- c(0.5, 0, 0.3, 0.2)
  wl <- DAISIE:::TRAISIE_compute_likelihood_stationary_weights(
    Lk_vec = lk, Mp = c(40, 60), M = 120, num_hidden_states = 2)
  w1 <- c(0.5 / 0.5 * 40 / 120, 0, 0.3 / 0.5 * 60 / 120, 0.2 / 0.5 * 60 / 120)
  expected <- w1 / sum(w1) + lk * (20 / 120) / sum(lk)
  expect_equal(wl, expected / sum(expected))
  expect_equal(sum(wl), 1)
})

test_that("add_brt_table_old: the table of branching times without colonization numbers", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  new <- DAISIE:::add_brt_table(Galapagos_datalist)
  old <- DAISIE:::add_brt_table_old(Galapagos_datalist)
  expect_equal(colnames(old[[1]]$brts_table),
               c("brt", "clade", "event", "endemic", "col"))
  # the same events; the old table has no colonization numbers
  expect_equal(old[[1]]$brts_table[, 1:4], new[[1]]$brts_table[, 1:4])
  expect_true(all(is.na(old[[1]]$brts_table[, "col"])))
  expect_equal(old[-1], new[-1])
  # an empty island
  empty <- list(list(island_age = 4, not_present = 100))
  expect_equal(DAISIE:::add_brt_table_old(empty)[[1]]$brts_table[1, ],
               c(brt = 4, clade = 0, event = 0, endemic = NA, col = NA))
  # an island with only a non-endemic species of unknown colonization time
  stac1 <- list(list(island_age = 4, not_present = 100),
                list(colonist_name = "a", branching_times = c(4, 4),
                     stac = 1, missing_species = 0))
  expect_equal(nrow(DAISIE:::add_brt_table_old(stac1)[[1]]$brts_table), 1)
  # recolonizations of simulated islands are added with full_table = TRUE
  set.seed(3)
  sims <- DAISIE_sim_cr(time = 2, M = 20, pars = c(1, 0.5, 20, 0.2, 0.5),
                        replicates = 1, divdepmodel = "IW",
                        plot_sims = FALSE, verbose = FALSE)
  island <- sims[[1]]
  island[[1]]$brts_table <- NULL
  n_col <- sum(vapply(island[-1], function(clade) {
    sum(vapply(clade$all_colonisations,
               function(col) length(col$event_times) - 1, numeric(1)))
  }, numeric(1)))
  plain <- DAISIE:::add_brt_table_old(island)[[1]]$brts_table
  full <- DAISIE:::add_brt_table_old(island, full_table = TRUE)[[1]]$brts_table
  expect_gt(nrow(full), nrow(plain))
  expect_true(all(is.na(full[!is.na(full[, "col"]), "endemic"])))
})

test_that("DAISIE_make_archipelago and DAISIE_make_global build datalists from tables", {
  archipelago_data <- data.frame(
    Archipelago = c("North", "South"),
    Age_oldest.Myr. = c(3, 2),
    Area.km2. = c(100, 50),
    Distance_continent = c(500, 800),
    Distance_nearest_big = c(200, 300),
    Total_species = c(3, 0)
  )
  phylo_data <- data.frame(
    Archipelago = c("North", "North"),
    Genus = c("Aus", "Bus"),
    Species = c("one", "two"),
    Subspecies = c("", ""),
    DAISIE_STATUS = c("Endemic", "Non_endemic"),
    Missing_spec = c(1, 0),
    BRANCHING_TIMES = c("2.1,1.2", "0.5")
  )
  north <- DAISIE:::DAISIE_make_archipelago("North", M = 100,
                                            phylo_data = phylo_data,
                                            archipelago_data = archipelago_data)
  expect_equal(north[[1]]$island_age, 3)
  expect_equal(north[[1]]$area, 100)
  expect_equal(north[[1]]$distance_continent, 500)
  expect_equal(north[[1]]$distance_nearest_big, 200)
  expect_equal(north[[1]]$name, "North")
  expect_null(north[[1]]$brts_table)
  expect_equal(north[[1]]$not_present, 98)
  expect_equal(length(north), 3)
  expect_equal(sort(vapply(north[-1], function(x) x$stac, numeric(1))),
               c(2, 4))
  south <- DAISIE:::DAISIE_make_archipelago("South", M = 100,
                                            phylo_data = phylo_data,
                                            archipelago_data = archipelago_data)
  expect_equal(length(south), 1)
  expect_equal(south[[1]]$not_present, 100)
  expect_message(
    global <- DAISIE:::DAISIE_make_global(c("North", "South"), M = 100,
                                          phylo_data = phylo_data,
                                          archipelago_data = archipelago_data),
    "North")
  expect_equal(global, list(north, south))
})
