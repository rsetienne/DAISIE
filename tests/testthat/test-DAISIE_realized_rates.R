# Realized rates of colonization, cladogenesis, anagenesis and extinction in
# simulations with record_events = TRUE (DAISIE_realized_rates())

test_that("events are decoded from the species-through-time table", {
  # Time, nI, nA, nC: start, then one row per event, then the present
  stt <- rbind(c(10, 0, 0, 0),
               c(9, 1, 0, 0),   # colonization
               c(8, 1, 0, 0),   # recolonization of the non-endemic species
               c(7, 0, 1, 0),   # anagenesis
               c(6, 0, 0, 2),   # cladogenesis of the anagenetic species
               c(5, 0, 0, 3),   # cladogenesis of a cladogenetic species
               c(4, 0, 0, 2),   # extinction of a cladogenetic species
               c(3, 0, 1, 0),   # extinction in a clade of two
               c(2, 1, 1, 0),   # colonization
               c(1.5, 0, 1, 2), # cladogenesis of the non-endemic species
               c(1, 0, 0, 2),   # extinction of the anagenetic species
               c(0, 0, 0, 2))
  colnames(stt) <- c("Time", "nI", "nA", "nC")
  ev <- DAISIE:::DAISIE_stt_events(stt)
  expect_equal(ev$time, c(9, 8, 7, 6, 5, 4, 3, 2, 1.5, 1))
  expect_equal(ev$event, c("colonization", "colonization", "anagenesis",
                           "cladogenesis", "cladogenesis", "extinction",
                           "extinction", "colonization", "cladogenesis",
                           "extinction"))
  expect_equal(ev$n_spec, c(0, 1, 1, 1, 2, 3, 2, 1, 2, 3))
  expect_equal(ev$n_imm, c(0, 1, 1, 0, 0, 0, 0, 0, 1, 0))
  expect_equal(ev$n_spec_after, c(ev$n_spec[-1], 2))
  bad <- stt[c(1, 2, 12), ]
  bad[2, 2:4] <- c(3, 0, 0)
  expect_error(DAISIE:::DAISIE_stt_events(bad), "Unknown change")
})

area_pars_rr <- function() {
  create_area_pars(max_area = 5000, current_area = 4000,
                   proportional_peak_t = 0.5, total_island_age = 15,
                   sea_level_amplitude = 0, sea_level_frequency = 0,
                   island_gradient_angle = 0)
}
sim_td_rr <- function(replicates, use_rcpp = FALSE, record_events = TRUE,
                      divdepmodel = "CS") {
  DAISIE_sim_time_dep(
    time = 10, M = 50, pars = c(0.3, 1, 0.5, 0.02, 0.5),
    replicates = replicates, area_pars = area_pars_rr(),
    hyper_pars = create_hyper_pars(d = 0.2, x = 0.1),
    island_ontogeny = "beta", sea_level = "const", divdepmodel = divdepmodel,
    plot_sims = FALSE, verbose = FALSE, record_events = record_events,
    use_rcpp = use_rcpp)
}

test_that("record_events stores the same events with the R and C++ code", {
  set.seed(1)
  r_sims <- sim_td_rr(2)
  set.seed(1)
  cpp_sims <- sim_td_rr(2, use_rcpp = TRUE)
  rec <- r_sims[[1]][[1]]$event_record
  expect_equal(names(rec), c("events", "units", "settings"))
  expect_equal(nrow(rec$units), 50)
  expect_true(nrow(rec$events) > 0)
  expect_true(all(rec$events$event %in% c("colonization", "cladogenesis",
                                          "anagenesis", "extinction")))
  expect_equal(rec$settings$island_ontogeny, 1)
  expect_equal(cpp_sims[[1]][[1]]$event_record$events, rec$events)
  # the number of species at the present follows from the events
  ev <- rec$events
  last <- tapply(seq_len(nrow(ev)), ev$unit, max)
  expect_equal(sum(ev$n_spec_after[last]),
               sum(r_sims[[1]][[1]]$stt_all[nrow(r_sims[[1]][[1]]$stt_all),
                                            c("nI", "nA", "nC")]))
  # without record_events the output is unchanged
  set.seed(1)
  plain <- sim_td_rr(2, record_events = FALSE)
  expect_null(plain[[1]][[1]]$event_record)
  r_sims[[1]][[1]]$event_record <- NULL
  r_sims[[2]][[1]]$event_record <- NULL
  expect_equal(plain, r_sims)
  # also for the constant-rate simulation (IW)
  set.seed(2)
  cr <- DAISIE_sim_cr(time = 3, M = 20, pars = c(1, 0.5, 10, 0.05, 0.5),
                      replicates = 1, divdepmodel = "IW", plot_sims = FALSE,
                      verbose = FALSE, record_events = TRUE)
  expect_equal(nrow(cr[[1]][[1]]$event_record$units), 1)
  expect_equal(cr[[1]][[1]]$event_record$units$mainland_n, 20)
  expect_error(DAISIE_sim_cr(time = 3, M = 20,
                             pars = c(1, 0.5, 10, 0.05, 0.5, 1, 0.5, 10, 0.05,
                                      0.5),
                             prop_type2_pool = 0.1, replicates = 1,
                             plot_sims = FALSE, verbose = FALSE,
                             record_events = TRUE),
               "one type of species")
})

test_that("the realized rates estimate the model rates", {
  skip_on_cran()
  # summed over replicates, the number of events in a window minus the
  # integral of the model rate over the window has expectation 0
  set.seed(3)
  sims <- sim_td_rr(40, use_rcpp = TRUE)
  rr <- DAISIE_realized_rates(sims, window = 2)
  expect_equal(nrow(rr), 40 * 4 * 5)
  tot <- aggregate(cbind(events, expected) ~ rate, data = rr, FUN = sum)
  z <- (tot$events - tot$expected) / sqrt(tot$expected)
  expect_true(all(abs(z) < 3))
  set.seed(4)
  cr <- DAISIE_sim_cr(time = 4, M = 100, pars = c(1.5, 1, 10, 0.01, 1),
                      replicates = 40, plot_sims = FALSE, verbose = FALSE,
                      record_events = TRUE)
  rr <- DAISIE_realized_rates(cr, window = 1)
  tot <- aggregate(cbind(events, expected) ~ rate, data = rr, FUN = sum)
  z <- (tot$events - tot$expected) / sqrt(tot$expected)
  expect_true(all(abs(z) < 3))
})

test_that("DAISIE_realized_rates: output, windows and models", {
  set.seed(5)
  sims <- sim_td_rr(2)
  rr <- DAISIE_realized_rates(sims)
  expect_equal(names(rr), c("replicate", "rate", "time_start", "time_end",
                            "time", "events", "exposure", "realized",
                            "lower", "upper", "expected", "model",
                            "limited_by"))
  expect_true(all(rr$time_start > rr$time_end))
  expect_equal(sort(unique(rr$rate)), sort(c("colonization", "cladogenesis",
                                             "anagenesis", "extinction")))
  ok <- !is.na(rr$realized)
  expect_equal(rr$realized[ok], rr$events[ok] / rr$exposure[ok])
  expect_equal(rr$model[ok], rr$expected[ok] / rr$exposure[ok])
  expect_true(all(rr$lower[ok] <= rr$realized[ok] &
                    rr$realized[ok] <= rr$upper[ok]))
  w <- attr(rr, "windows")
  expect_equal(nrow(w), 8)
  expect_true(all(rr$limited_by %in% c("events", "change")))
  # the adaptive windows of a rate divide the island age; the model expects
  # n_min = 25 events in each window that is limited by the events (except
  # the last one)
  for (k in seq_len(nrow(w))) {
    sel <- which(rr$replicate == w$replicate[k] & rr$rate == w$rate[k])
    expect_equal(length(sel), w$n_windows[k])
    expect_equal(sum(rr$time_start[sel] - rr$time_end[sel]), 10)
    expect_equal(rr$time_start[sel[1]], 10)
    expect_equal(rr$time_start[sel[-1]], rr$time_end[sel[-length(sel)]])
    by_events <- sel[rr$limited_by[sel] == "events"]
    by_events <- by_events[by_events != max(sel)]
    expect_true(all(rr$expected[by_events] >= 25 - 1e-6))
    expect_equal(w$n_change[k], sum(rr$limited_by[sel] == "change"))
  }
  # adaptive sliding windows
  rs <- DAISIE_realized_rates(sims, method = "sliding", replicates = 1,
                              step = 0.5)
  expect_equal(nrow(rs[rs$rate == "cladogenesis", ]), 20)
  cl <- rs[rs$rate == "cladogenesis" & rs$limited_by == "events", ]
  expect_true(all(abs(cl$expected - 25) < 1e-6 | cl$time_start == 10 |
                    cl$time_end == 0))
  # colonization per mainland species: exposure is M times the window
  col <- rr[rr$rate == "colonization", ]
  expect_equal(col$exposure, 50 * (col$time_start - col$time_end))
  # a given width, and sliding windows
  rr2 <- DAISIE_realized_rates(sims, window = 2.5, replicates = 2)
  expect_equal(unique(rr2$replicate), 2)
  expect_equal(unique(rr2$limited_by), "user")
  expect_equal(nrow(rr2), 4 * 4)
  rr3 <- DAISIE_realized_rates(sims, window = 2.5, method = "sliding",
                               replicates = 1)
  expect_equal(nrow(rr3[rr3$rate == "cladogenesis", ]), 16)
  expect_equal(unique(round(rr3$time_start - rr3$time_end, 10)), 2.5)
  # the model rates with the parameters of the simulation, given as estimates
  est <- data.frame(lambda_c = 0.3, mu = 1, K = 0.5, gamma = 0.02,
                    lambda_a = 0.5, d = 0.2, x = 0.1, loglik = -1, df = 7,
                    conv = 0)
  rr4 <- DAISIE_realized_rates(sims, window = 2.5, replicates = 2,
                               model = est)
  expect_equal(rr4, rr2)
  rr5 <- DAISIE_realized_rates(sims, window = 2.5, replicates = 2,
                               model = list(pars = c(0.3, 1, 0.5, 0.02, 0.5)))
  expect_equal(rr5, rr2)
  # other parameters change only the model rates
  est$lambda_c <- 0.6
  rr6 <- DAISIE_realized_rates(sims, window = 2.5, replicates = 2,
                               model = est)
  expect_equal(rr6$events, rr2$events)
  expect_equal(rr6$exposure, rr2$exposure)
  clado <- rr2$rate == "cladogenesis" & rr2$exposure > 0
  expect_true(all(rr6$model[clado] >= rr2$model[clado]))
  expect_true(any(rr6$model[clado] > rr2$model[clado]))
  # without d and x the estimates are of the constant-rate model
  rr7 <- DAISIE_realized_rates(sims, window = 2.5, replicates = 2,
                               model = est[, c("lambda_c", "mu", "K", "gamma",
                                               "lambda_a")])
  expect_false(isTRUE(all.equal(rr7$model, rr6$model)))
  expect_error(DAISIE_realized_rates(sims, model = data.frame(mu = 1)),
               "lambda_c")
  expect_error(DAISIE_realized_rates(sims, window = -1), "window")
  set.seed(6)
  plain <- sim_td_rr(1, record_events = FALSE)
  expect_error(DAISIE_realized_rates(plain), "record_events = TRUE")
})
