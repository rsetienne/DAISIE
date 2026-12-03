# Rescaled integration of the DAISIE_DE equations
#
# The state variables of the DE equations are of two kinds. The variables E,
# DM3 and DA3 are probabilities of events that leave no observed trace (they
# stay between 0 and 1). The other variables (DE, DM1, DM2, DA1, DA2) are
# likelihoods of the observed data; their equations are linear and
# homogeneous in these variables, with coefficients that depend only on E, DM3
# and DA3. Multiplying all of them by the same constant therefore multiplies
# the solution by that constant.
#
# These likelihoods can become very small: they decay roughly as
# exp(-(lambda^c + mu + gamma + lambda^a) t) along a branch, and the
# likelihood of a clade is a product over all its branches. Two things then go
# wrong when they are integrated as they are:
# 1. Once they are below the absolute tolerance of the ODE solver, the step
#    size control ignores them and the solution is inaccurate or even
#    negative (e.g. non-endemic species with a high anagenesis rate).
# 2. They underflow to 0 when the log likelihood is below about -745 (large
#    endemic clades), giving -Inf, and the n-sampling methods fail.
# Therefore the likelihood variables are divided by their maximum at the start
# of each integration step, and the logarithm of the scale factor is
# accumulated separately. An integration interval is split into pieces in
# which the likelihood variables can decay by at most a factor
# exp(-DAISIE_DE_max_decay()).

#' Names of the DAISIE_DE state variables that are likelihoods of the data
#' @return character vector
#' @noRd
DAISIE_DE_likelihood_vars <- function() {
  c("DE", "DM1", "DM2", "DA1", "DA2")
}

#' Maximum number of e-folds that the likelihood variables may decay within
#' one call to the ODE solver
#' @noRd
DAISIE_DE_max_decay <- function() {
  10
}

#' Divide the likelihood variables of a state by their largest modulus
#' @param x state: a named vector, or a matrix with named columns (power
#'   series coefficients)
#' @param logscale log of the scale factor of the likelihood variables in x
#' @return list with the rescaled state and its log scale factor
#' @noRd
DAISIE_DE_normalize <- function(x, logscale) {
  vars <- if (is.matrix(x)) colnames(x) else names(x)
  is_lik <- vars %in% DAISIE_DE_likelihood_vars()
  if (!any(is_lik)) {
    return(list(x = x, logscale = logscale))
  }
  if (is.matrix(x)) {
    s <- max(Mod(x[, is_lik]))
  } else {
    s <- max(Mod(x[is_lik]))
  }
  if (is.finite(s) && s > 0) {
    if (is.matrix(x)) {
      x[, is_lik] <- x[, is_lik] / s
    } else {
      x[is_lik] <- x[is_lik] / s
    }
    logscale <- logscale + log(s)
  }
  return(list(x = x, logscale = logscale))
}

#' Split the output times of an integration into pieces that can be solved
#' without rescaling
#' @param time increasing vector of output times
#' @param max_dt maximum length of a piece
#' @return list of pieces; each piece has the times to pass to the solver and,
#'   for each of these times except the first, the index of that time in
#'   \code{time} (\code{NA} for the extra times that split a long interval)
#' @noRd
DAISIE_DE_time_pieces <- function(time, max_dt) {
  pieces <- list()
  n <- length(time)
  a <- 1
  while (a < n) {
    if (time[a + 1] - time[a] > max_dt) {
      m <- ceiling((time[a + 1] - time[a]) / max_dt)
      grid <- seq(time[a], time[a + 1], length.out = m + 1)
      grid[m + 1] <- time[a + 1]
      for (k in seq_len(m)) {
        pieces[[length(pieces) + 1]] <- list(
          times = grid[k:(k + 1)],
          out = if (k == m) a + 1 else NA_integer_
        )
      }
      a <- a + 1
    } else {
      b <- a + 1
      while (b < n && time[b + 1] - time[a] <= max_dt) {
        b <- b + 1
      }
      pieces[[length(pieces) + 1]] <- list(times = time[a:b], out = (a + 1):b)
      a <- b
    }
  }
  return(pieces)
}

#' Solve the DAISIE_DE equations along a branch with rescaling of the
#' likelihood variables
#' @param interval_name name of the system of equations, e.g. "interval2_ES"
#' @param initial_conditions named vector of initial conditions (real or
#'   complex), or, if \code{series = TRUE}, a matrix of power series
#'   coefficients with one named column per variable
#' @param time increasing vector of times at which the solution is wanted;
#'   the first element is the time of the initial conditions
#' @param parameter c(lambda^c, mu_E, mu_NE, gamma, lambda^a)
#' @param logscale log of the scale factor of the likelihood variables in the
#'   initial conditions
#' @param series whether the state is a power series (see
#'   DAISIE_DE_solve_branch_series)
#' @return list with \code{states}, a list with the (rescaled) state at each
#'   time in \code{time}, and \code{logscale}, the log of the scale factor of
#'   the likelihood variables at each time. The actual likelihood variables
#'   are the rescaled ones times exp(logscale).
#' @noRd
DAISIE_DE_solve_scaled <- function(interval_name,
                                   initial_conditions,
                                   time,
                                   parameter,
                                   methode,
                                   atol,
                                   rtol,
                                   logscale = 0,
                                   series = FALSE) {
  rate <- parameter[[1]] + max(parameter[[2]], parameter[[3]]) +
    parameter[[4]] + parameter[[5]]
  max_dt <- if (is.finite(rate) && rate > 0) {
    DAISIE_DE_max_decay() / rate
  } else {
    Inf
  }
  solve_piece <- function(x, times) {
    if (series) {
      return(DAISIE_DE_solve_branch_series(interval_name = interval_name,
                                           init = x,
                                           time = times,
                                           parameter = parameter,
                                           methode = methode,
                                           atol = atol,
                                           rtol = rtol))
    }
    if (startsWith(methode, "odeint::")) {
      interval_func <- interval_name
    } else {
      interval_func <- get(interval_name, mode = "function")
    }
    sol <- DAISIE_DE_solve_branch(interval_func = interval_func,
                                  initial_conditions = x,
                                  time = times,
                                  parameter = parameter,
                                  methode = methode,
                                  atol = atol,
                                  rtol = rtol)
    vars <- names(x)
    lapply(seq_len(nrow(sol)), function(i) {
      out <- sol[i, vars]
      names(out) <- vars
      out
    })
  }
  n <- length(time)
  states <- vector("list", n)
  scales <- numeric(n)
  current <- DAISIE_DE_normalize(initial_conditions, logscale)
  states[[1]] <- current$x
  scales[1] <- current$logscale
  for (piece in DAISIE_DE_time_pieces(time, max_dt)) {
    current <- DAISIE_DE_normalize(current$x, current$logscale)
    sol <- solve_piece(current$x, piece$times)
    for (j in seq_along(piece$out)) {
      if (!is.na(piece$out[j])) {
        states[[piece$out[j]]] <- sol[[j + 1]]
        scales[piece$out[j]] <- current$logscale
      }
    }
    current$x <- sol[[length(sol)]]
  }
  return(list(states = states, logscale = scales))
}
