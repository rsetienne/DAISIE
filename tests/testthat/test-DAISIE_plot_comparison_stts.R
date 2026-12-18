test_that("abuse", {
  expect_error(
    DAISIE_plot_comparison_stts(
      time = 5,
      plot_lists_simulations = "?",
      plot_lists_simulations_MLE = "?",
      type = "nonsense"
    ),
    "type should be 'all_species', 'type1_species' or 'type2_species'"
  )
})

test_that("use", {
  local_null_device()
  utils::data(islands_1type_1000reps, package = "DAISIE")
  plot_lists <- DAISIE_convert_to_classic_plot(islands_1type_1000reps[1:50])
  plot_lists_mle <- DAISIE_convert_to_classic_plot(
    islands_1type_1000reps[51:100])
  # simulations with the estimates, as lines
  mle_lines <- lapply(1:3, function(i) {
    list(list(stt_average = plot_lists_mle$all_species$stt_average))
  })
  expect_silent(DAISIE_plot_comparison_stts(
    time = 4, plot_lists_simulations = plot_lists,
    plot_lists_simulations_MLE = mle_lines, type = "all_species",
    kind_of_plot = "line"))
  # or as a shaded interval
  expect_silent(DAISIE_plot_comparison_stts(
    time = 4, plot_lists_simulations = plot_lists,
    plot_lists_simulations_MLE = plot_lists_mle, type = "all_species",
    kind_of_plot = "shade"))
  # nothing to plot for a type that is not in the simulations
  expect_null(DAISIE_plot_comparison_stts(
    time = 4, plot_lists_simulations = plot_lists["all_species"],
    plot_lists_simulations_MLE = plot_lists_mle, type = "type2_species"))
  expect_error(DAISIE_plot_comparison_stts(
    time = 4, plot_lists_simulations = plot_lists,
    plot_lists_simulations_MLE = plot_lists_mle, type = "all_species",
    kind_of_plot = "dots"), "'line' or 'shade'")
})
