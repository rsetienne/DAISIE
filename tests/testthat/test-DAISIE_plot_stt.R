test_that("use", {
  local_null_device()
  utils::data(islands_1type_1000reps, package = "DAISIE")
  plot_lists <- DAISIE_convert_to_classic_plot(
    simulation_outputs = islands_1type_1000reps
  )
  type <- names(plot_lists)[1]
  expect_silent(
    DAISIE_plot_stt(
      plot_plus_one = FALSE,
      time = 4,
      plot_lists = plot_lists,
      type = type
    )
  )
})

test_that("two types of species", {
  local_null_device()
  utils::data(islands_2types_1000reps, package = "DAISIE")
  sims <- islands_2types_1000reps[1:50]
  plot_lists <- DAISIE_convert_to_classic_plot(simulation_outputs = sims)
  expect_equal(names(plot_lists),
               c("all_species", "type1_species", "type2_species"))
  for (type in names(plot_lists)) {
    expect_equal(names(plot_lists[[type]]),
                 c("stt_average", "stt_q0.025", "stt_q0.25", "stt_q0.75",
                   "stt_q0.975"))
  }
  # the medians of the two types add up to about the median of all species
  # at the present; the totals of the types are the totals of all species
  n <- nrow(plot_lists$all_species$stt_average)
  expect_equal(plot_lists$all_species$stt_average[, "Time"],
               plot_lists$type1_species$stt_average[, "Time"])
  final <- vapply(sims, function(s) {
    sum(s[[1]]$stt_all[nrow(s[[1]]$stt_all), c("nI", "nA", "nC")])
  }, numeric(1))
  expect_equal(unname(plot_lists$all_species$stt_average[n, "Total"]),
               stats::median(final))
  for (type in names(plot_lists)) {
    expect_silent(DAISIE_plot_stt(plot_plus_one = TRUE, time = 4,
                                  plot_lists = plot_lists, type = type))
  }
  expect_error(DAISIE_convert_to_classic_plot("nonsense"),
               "should be a set of simulation outputs")
})

test_that("simulations with two trait states", {
  local_null_device()
  trait_pars <- create_trait_pars(trans_rate = 0.5, immig_rate2 = 0.01,
                                  ext_rate2 = 0.5, ana_rate2 = 0.1,
                                  clado_rate2 = 0.2, trans_rate2 = 0.2,
                                  M2 = 20)
  set.seed(1)
  sims <- DAISIE_sim_trait_dep(time = 2, M = 20,
                               pars = c(0.3, 0.5, Inf, 0.02, 0.2),
                               replicates = 3, trait_pars = trait_pars,
                               plot_sims = FALSE, verbose = FALSE)
  plot_lists <- DAISIE_convert_to_classic_plot(sims, trait_pars = trait_pars)
  expect_equal(names(plot_lists),
               c("all_species", "type1_species", "type2_species"))
  stt <- sims[[1]][[1]]$stt_all
  median_stt <- DAISIE_extract_stt_median(sims, trait_pars = trait_pars)
  expect_equal(colnames(median_stt),
               c("Time", "nI", "nA", "nC", "Endemic", "Total"))
  expect_equal(nrow(median_stt), nrow(stt))
  # the median of the totals of both trait states at the present
  final <- vapply(sims, function(s) {
    stt_all <- s[[1]]$stt_all
    sum(stt_all[nrow(stt_all), c("nI", "nA", "nC", "nI2", "nA2", "nC2")])
  }, numeric(1))
  expect_equal(unname(median_stt[nrow(median_stt), "Total"]),
               stats::median(final))
  expect_silent(DAISIE_plot_sims(sims, trait_pars = trait_pars))
})
