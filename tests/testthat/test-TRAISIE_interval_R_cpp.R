# The right-hand sides of the TRAISIE intervals exist in R
# (TRAISIE_interval2, 3, 4) and in C++ (src/TRAISIE_rhs.h). They must give the
# same solution, also for the terms with the colonization rate of the mainland
# ancestor (sum_dist_g_) and for a trait_mainland_ancestor that is not a vector
# of 0s and 1s.
test_that("R and C++ TRAISIE interval functions agree", {
  testthat::skip_on_cran()
  set.seed(42)
  num_observed_states <- 2
  num_hidden_states <- 2
  n <- num_observed_states * num_hidden_states
  q <- matrix(stats::runif(n * n, 0, 0.3), n)
  diag(q) <- 0
  p <- matrix(0, n, n)
  p[1, 2] <- 1
  parameter <- list(stats::runif(n, 0.2, 1), stats::runif(n, 0.1, 0.5),
                    stats::runif(n, 0.01, 0.1), stats::runif(n, 0.1, 1), q, p)
  sizes <- c(4 * n + 1, 5 * n + 2, 2 * n + 1)
  for (trait_mainland_ancestor in list(NA, c(0, 0, 1, 1), c(0, 1, 0, 0),
                                       c(0.1, 0.2, 0.3, 0.4))) {
    for (k in 1:3) {
      initial_conditions <- stats::runif(sizes[k])
      solution_r <- DAISIE:::TRAISIE_solve_branch(
        interval_func = get(paste0("TRAISIE_interval", k + 1),
                            envir = asNamespace("DAISIE")),
        initial_conditions = initial_conditions,
        time = c(0, 2),
        parameter = parameter,
        trait_mainland_ancestor = trait_mainland_ancestor,
        methode = "lsoda",
        atol = 1e-12,
        rtol = 1e-12
      )
      interval_func <- paste0("TRAISIE_interval", k + 1)
      solution_cpp <- DAISIE:::TRAISIE_solve_branch(
        interval_func = interval_func,
        initial_conditions = initial_conditions,
        time = c(0, 2),
        parameter = parameter,
        trait_mainland_ancestor = trait_mainland_ancestor,
        methode = "odeint::runge_kutta_cash_karp54",
        atol = 1e-12,
        rtol = 1e-12
      )
      testthat::expect_equal(solution_cpp[2, ], solution_r[2, ],
                             tolerance = 1e-8,
                             info = paste("interval", k + 1,
                                          "trait_mainland_ancestor",
                                          paste(trait_mainland_ancestor,
                                                collapse = " ")))
    }
  }
  # one value per observed state only: refused (the C++ code would read
  # beyond the end of the vector)
  testthat::expect_error(
    DAISIE:::TRAISIE_solve_branch(
      interval_func = "TRAISIE_interval4",
      initial_conditions = stats::runif(2 * n + 1),
      time = c(0, 2),
      parameter = parameter,
      trait_mainland_ancestor = c(0, 1),
      methode = "odeint::runge_kutta_cash_karp54",
      atol = 1e-12,
      rtol = 1e-12
    ),
    "one value per state"
  )
})
