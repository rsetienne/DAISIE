#' @name DAISIE_DE_logpNE
#' @title Function to calculate the likelihood of observing a non-endemic lineage
#' with fixed colonization time. This is valid for infinite K according to the DE
#' equations.
#' @description This function calculates the log-likelihood of observing a non-endemic lineage
#' with fixed colonization time. This is valid for infinite K according to the DE
#' equations.
#' @inheritParams default_params_doc
#' @return the loglikelihood
#' @examples
#'
#' # Select a dataset from a DAISIE package
#'
#' data(Galapagos_datalist)
#' datalist <- Galapagos_datalist
#' brts <- datalist[[3]]$branching_times
#' # Define example parameters
#' pars1 <- c(2.546591, 2.678781, 2.678781, 0.009326754, 1.008583)
#'
#' # choose the method to solve the system of differential equations
#' log_likelihood <- DAISIE_DE_logpNE(brts = brts,
#'                                    stac = 4,
#'                                    pars1 = pars1,
#'                                    methode = "odeint::runge_kutta_cash_karp54",
#'                                    reltolint = 1e-16,
#'                                    abstolint = 1e-16)
#' @noRd
DAISIE_DE_logpNE <- function(brts,
                             pars1,
                             stac,
                             methode = "odeint::runge_kutta_cash_karp54",
                             reltolint = 1e-15,
                             abstolint = 1e-15) {

  if (!(stac %in% c(1, 4, 8))) {
    stop("NE only supports stac values of 1, 4 and 8")
  }

  t0 <- brts[1]
  t1 <- brts[2]
  t2 <- brts[3]
  tp <- 0
  solve <- function(interval_name, initial_conditions, time, logscale) {
    DAISIE_DE_solve_scaled(interval_name = interval_name,
                           initial_conditions = initial_conditions,
                           time = time,
                           parameter = pars1,
                           methode = methode,
                           atol = abstolint,
                           rtol = reltolint,
                           logscale = logscale)
  }

  # Interval [tp, t1] (stac 1 and 4) or [tp, t2] (stac 8)
  if (stac == 1) { # NE_max_age
    solution1 <- solve("interval3_NE", c(DM1 = 0, DM2 = 1, E = 0, DA2 = 0),
                       c(tp, t1), 0)
  } else if (stac == 8) {
    solution1 <- solve("interval2_NE", c(DM2 = 1, E = 0), c(tp, t2), 0)
  } else {
    solution1 <- solve("interval2_NE", c(DM2 = 1, E = 0), c(tp, t1), 0)
  }
  state1 <- solution1$states[[2]]
  logscale1 <- solution1$logscale[2]

  if (stac == 8) { # max_min age: interval [t2, t1]
    solution1 <- solve("interval3_NE",
                       c(DM1 = 0, DM2 = state1[["DM2"]], E = state1[["E"]], DA2 = 0),
                       c(t2, t1), logscale1)
    state1 <- solution1$states[[2]]
    logscale1 <- solution1$logscale[2]
  }

  if (stac == 1 || stac == 8) {
    initial_conditions2 <- c(DA1 = state1[["DA2"]],
                             DM1 = state1[["DM1"]],
                             E   = state1[["E"]])
  } else { # stac = 4, NE
    initial_conditions2 <- c(DA1 = pars1[4] * state1[["DM2"]],
                             DM1 = pars1[4] * state1[["DM2"]],
                             E   = state1[["E"]])
  }

  # Interval [t1, t0]
  solution2 <- solve("interval4", initial_conditions2, c(t1, t0), logscale1)

  # Extract log-likelihood
  return(log(solution2$states[[2]][["DA1"]]) + solution2$logscale[2])
}
