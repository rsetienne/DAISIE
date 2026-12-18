test_that("minimal use", {
  expect_true(
    are_area_pars(
      create_area_pars(
        max_area = 10,
        current_area = 1,
        proportional_peak_t = 0.5,
        total_island_age = 5,
        sea_level_amplitude = 5,
        sea_level_frequency = 10,
        island_gradient_angle = 45)))
})

test_that("abuse", {
  area_pars <- create_area_pars(
    max_area = 10, current_area = 1, proportional_peak_t = 0.5,
    total_island_age = 5, sea_level_amplitude = 5, sea_level_frequency = 10,
    island_gradient_angle = 45)
  expect_true(are_area_pars(NULL))
  expect_false(are_area_pars(unlist(area_pars)))
  for (name in names(area_pars)) {
    expect_false(are_area_pars(area_pars[names(area_pars) != name]))
  }
  wrong <- list(max_area = -1, proportional_peak_t = -0.1,
                total_island_age = -1, sea_level_amplitude = -1,
                sea_level_frequency = -1, island_gradient_angle = -1)
  for (name in names(wrong)) {
    bad <- area_pars
    bad[[name]] <- wrong[[name]]
    expect_false(are_area_pars(bad))
  }
  bad <- area_pars
  bad$proportional_peak_t <- 1
  expect_false(are_area_pars(bad))
  bad <- area_pars
  bad$island_gradient_angle <- 91
  expect_false(are_area_pars(bad))
})
