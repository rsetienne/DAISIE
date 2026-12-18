test_that("create_pars", {
  expect_equal(create_pars(clado_rate = 1, ext_rate = 2, carr_cap = 3,
                           immig_rate = 4, ana_rate = 5), 1:5)
  expect_error(create_pars(-1, 2, 3, 4, 5), "clado_rate")
  expect_error(create_pars(1, -2, 3, 4, 5), "ext_rate")
  expect_error(create_pars(1, 2, -3, 4, 5), "carr_cap")
  expect_error(create_pars(1, 2, 3, -4, 5), "immig_rate")
  expect_error(create_pars(1, 2, 3, 4, -5), "ana_rate")
})

test_that("create_CS_version", {
  expect_equal(create_CS_version(),
               list(model = 1, function_to_optimize = "DAISIE",
                    sampling = "n", dd_recolonization = FALSE))
  expect_error(create_CS_version(model = 4), "model must be either 1, 2 or 3")
  expect_error(create_CS_version(model = 2), "relaxed_par required")
  standard <- create_CS_version(model = 2, relaxed_par = "cladogenesis",
                                par_sd = 1)
  expect_equal(standard$integration_method, "standard")
  expect_null(standard$sample_size)
  mc <- create_CS_version(model = 2, relaxed_par = "cladogenesis",
                          integration_method = "MC", seed = 1,
                          sample_size = 10)
  expect_equal(mc[c("integration_method", "seed", "sample_size")],
               list(integration_method = "MC", seed = 1, sample_size = 10))
  stratified <- create_CS_version(model = 2, relaxed_par = "extinction",
                                  integration_method = "stratified",
                                  sample_size = 20)
  expect_equal(stratified$sample_size, 20)
  expect_null(stratified$seed)
  expect_equal(create_CS_version(model = 3)$model, 3)
  de <- create_CS_version(function_to_optimize = "DAISIE_DE")
  expect_equal(de$n_method, "power_series")
  de_rho <- create_CS_version(function_to_optimize = "DAISIE_DE",
                              sampling = "rho")
  expect_true(is.na(de_rho$n_method))
  expect_true(create_CS_version(dd_recolonization = TRUE)$dd_recolonization)
})
