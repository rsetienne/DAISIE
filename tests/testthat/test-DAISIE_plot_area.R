area_pars_plot <- function(...) {
  pars <- list(max_area = 5000,
               current_area = 1500,
               proportional_peak_t = 0.3,
               total_island_age = 12,
               sea_level_amplitude = 0,
               sea_level_frequency = 0,
               island_gradient_angle = 0)
  utils::modifyList(pars, list(...))
}

with_null_device <- function(code) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  code
}

test_that("beta ontogeny: area from emergence to the current area", {
  area_pars <- do.call(create_area_pars, area_pars_plot())
  out <- with_null_device(
    DAISIE_plot_area(current_island_age = 10,
                     area_pars = area_pars,
                     island_ontogeny = "beta")
  )
  expect_true(is.data.frame(out))
  expect_named(out, c("time", "area"))
  expect_equal(nrow(out), 1001)
  expect_equal(out$time[1], 0)
  expect_equal(out$time[nrow(out)], 10)
  expect_equal(out$area[1], 0)
  expect_equal(out$area[nrow(out)], 1500, tolerance = 1e-4)
  expect_equal(max(out$area), 5000, tolerance = 1e-3)
  expect_equal(out$time[which.max(out$area)], 3.6, tolerance = 0.01)
  # same area as used in the simulation
  peak <- DAISIE:::calc_peak(total_time = 10, area_pars = area_pars)
  expect_equal(
    out$area[501],
    DAISIE:::island_area(timeval = out$time[501], total_time = 10,
                         area_pars = area_pars, peak = peak,
                         island_ontogeny = 1, sea_level = 0)
  )
})

test_that("triangle ontogeny includes the peak", {
  area_pars <- do.call(create_area_pars, area_pars_plot())
  out <- with_null_device(
    DAISIE_plot_area(current_island_age = 10,
                     area_pars = area_pars,
                     island_ontogeny = "triangle",
                     n_points = 11)
  )
  expect_true((0.3 * 12) %in% out$time)
  expect_equal(max(out$area), 5000)
  expect_equal(out$area[nrow(out)], 1500)
})

test_that("submergence by the sea level gives exact times of area 0", {
  area_pars <- do.call(
    create_area_pars,
    area_pars_plot(sea_level_amplitude = 15,
                   sea_level_frequency = 5,
                   island_gradient_angle = 45)
  )
  out <- with_null_device(
    DAISIE_plot_area(current_island_age = 10,
                     area_pars = area_pars,
                     island_ontogeny = "triangle",
                     sea_level = "sine",
                     n_points = 201)
  )
  expect_gt(nrow(out), 201)
  expect_true(any(out$area == 0 & out$time > 0))
  expect_false(is.unsorted(out$time))
  zero <- which(out$area == 0)
  extra <- setdiff(out$time, seq(0, 10, length.out = 201))
  extra <- setdiff(extra, 0.3 * 12)
  expect_gt(length(extra), 0)
  expect_true(all(extra %in% out$time[zero]))
})

test_that("constant area is 1", {
  area_pars <- do.call(create_area_pars, area_pars_plot(max_area = 1))
  out <- with_null_device(
    DAISIE_plot_area(current_island_age = 10,
                     area_pars = area_pars,
                     island_ontogeny = "const",
                     n_points = 5)
  )
  expect_equal(out$area, rep(1, 5))
})

test_that("graphical arguments replace the defaults", {
  area_pars <- do.call(create_area_pars, area_pars_plot())
  expect_silent(
    with_null_device(
      DAISIE_plot_area(current_island_age = 10,
                       area_pars = area_pars,
                       main = "Area", col = "darkgreen", lwd = 2,
                       xlab = "Million years since emergence")
    )
  )
})

test_that("invalid input gives an error", {
  area_pars <- do.call(create_area_pars, area_pars_plot())
  expect_error(
    DAISIE_plot_area(current_island_age = 13, area_pars = area_pars),
    "cannot be larger"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = -1, area_pars = area_pars),
    "positive"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 10, area_pars = area_pars,
                     island_ontogeny = "linear"),
    "island_ontogeny"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 10, area_pars = area_pars,
                     sea_level = "rising"),
    "sea_level"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 10, area_pars = list(a = 1)),
    "create_area_pars"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 3, area_pars = area_pars,
                     island_ontogeny = "triangle"),
    "peak"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 10, area_pars = area_pars,
                     n_points = 1),
    "n_points"
  )
  expect_error(
    DAISIE_plot_area(current_island_age = 10,
                     area_pars = do.call(create_area_pars,
                                         area_pars_plot(current_area = 6000)),
                     island_ontogeny = "triangle"),
    "larger than the maximum area"
  )
})

test_that("the internal ggplot2 plots of the area and the rates", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("gridExtra")
  area_pars <- do.call(create_area_pars, area_pars_plot())
  out <- with_null_device(suppressWarnings(
    DAISIE:::DAISIE_plot_pc_rates(
      total_time = 10,
      pars = c(0.1, 1.5, 0.02, 0.005, 0.3),
      island_ontogeny = "beta",
      area_pars = area_pars,
      peak = DAISIE:::calc_peak(total_time = 10, area_pars = area_pars),
      hyper_pars = create_hyper_pars(d = 0.25, x = 0.15),
      resolution = 0.05
    )
  ))
  expect_s3_class(out, "gtable")
})
