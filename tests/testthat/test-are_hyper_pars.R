test_that("use and abuse", {
  expect_true(are_hyper_pars(create_hyper_pars(d = 0.2, x = 0.1)))
  expect_false(are_hyper_pars(c(d = 0.2, x = 0.1)))
  expect_false(are_hyper_pars(list(d = "a", x = 0.1)))
  expect_false(are_hyper_pars(list(x = 0.1)))
  expect_false(are_hyper_pars(list(d = 0.2)))
  expect_false(are_hyper_pars(list(d = 0.2, x = list("a"))))
})
