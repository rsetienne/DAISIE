#' branch solving for TRAISIE
#' @description
#' solve along branch
#' @inheritParams default_params_doc
#' @param interval_func chosen function for interval, can also be string if
#' using Rcpp
#' @param initial_conditions vector of initial conditions
#' @param time vector with two time points
#' @export
TRAISIE_solve_branch <- function(interval_func,
                                 initial_conditions,
                                 time,
                                 parameter,
                                 trait_mainland_ancestor,
                                 methode =  "odeint::runge_kutta_cash_karp54",
                                 atol,
                                 rtol) {
  # one value per state (observed x hidden) or NA; the C++ code reads
  # trait_mainland_ancestor[i] for every state i
  if (!all(is.na(trait_mainland_ancestor)) &&
      length(trait_mainland_ancestor) != length(parameter[[3]])) {
    stop("trait_mainland_ancestor must have one value per state ",
         "(observed x hidden), or be NA.")
  }
  solution <- c()
  if (startsWith(methode, "odeint::")) {
    interval_name <- as.character(substitute(interval_func))
    if (interval_name == "interval_func") {
      interval_name <- interval_func # got passed as string
    }
    solution <- TRAISIE_solve_branch_cpp(interval_name,
                                         initial_conditions,
                                         time,
                                         parameter,
                                         trait_mainland_ancestor,
                                         methode,
                                         atol,
                                         rtol)
  } else {
    parameter[[7]] <- trait_mainland_ancestor
    solution <- deSolve::ode(
      y = initial_conditions,
      times = time,
      func = interval_func,
      parms = parameter,
      method = methode,
      atol = atol,
      rtol = rtol
    )
    solution <- matrix(solution[, -1], nrow = 2)
  }

  return(solution)
}

#' @keywords internal
TRAISIE_solve_branch_cpp <- function(chosen_func,
                                     initial_conditions,
                                     time,
                                     parameter,
                                     trait_mainland_ancestor,
                                     methode = "odeint::runge_kutta_cash_karp54",
                                     atol = 1e-15,
                                     rtol = 1e-15) {

  lambda_c <- parameter[[1]]
  mus      <- parameter[[2]]
  gammas   <- parameter[[3]]
  lambda_a <- parameter[[4]]
  q_matrix       <- parameter[[5]]
  p_value       <- parameter[[6]]

  # Complex start values (missing species, see TRAISIE_n) use the
  # complex version of the C++ solver. The routine names are written out in
  # each .Call() so that R CMD check can verify their registration.
  if (is.complex(initial_conditions)) {
    solution <- .Call("TRAISIE_branch_cpp_complex",
                      lambda_c, lambda_a, mus, gammas, q_matrix, p_value,
                      trait_mainland_ancestor, chosen_func, methode,
                      initial_conditions, time, atol, rtol)
  } else {
    solution <- .Call("TRAISIE_branch_cpp",
                      lambda_c, lambda_a, mus, gammas, q_matrix, p_value,
                      trait_mainland_ancestor, chosen_func, methode,
                      initial_conditions, time, atol, rtol)
  }

  res <- matrix(data = NA, nrow = 2, ncol = length(solution$states))
  res[1, ] <- initial_conditions
  res[2, ] <- solution$states

  return(res)
}

