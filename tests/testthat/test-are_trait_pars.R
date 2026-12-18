test_that("minimal use", {
  testthat::expect_true(
    are_trait_pars(
      create_trait_pars(
        trans_rate = 0.5,
        immig_rate2 = 0.1,
        ext_rate2 = 0.2,
        ana_rate2 = 0.3,
        clado_rate2 = 0.4,
        trans_rate2 = 0.5,
        M2 = 1000)))
})

test_that("abuse", {
  trait_pars <- create_trait_pars(trans_rate = 0.5, immig_rate2 = 0.1,
                                  ext_rate2 = 0.2, ana_rate2 = 0.3,
                                  clado_rate2 = 0.4, trans_rate2 = 0.5,
                                  M2 = 1000)
  expect_true(are_trait_pars(NULL))
  expect_false(are_trait_pars(unlist(trait_pars)))
  for (name in names(trait_pars)) {
    expect_false(are_trait_pars(trait_pars[names(trait_pars) != name]))
    bad <- trait_pars
    bad[[name]] <- -1
    expect_false(are_trait_pars(bad))
  }
})
