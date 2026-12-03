#' @name DAISIE_DE_logpES
#' @title Function to calculate the likelihood of observing an endemic singleton
#' lineage with fixed colonization time. This is valid for infinite K according
#' to the DE equations.
#' @description This function calculates the log-likelihood of observing an
#' endemic singleton lineage with fixed colonization time. This is valid for
#' infinite K according to the DE equations.
#' @inheritParams default_params_doc
#' @param power_series If \code{TRUE}, \code{missnumspec = m} is taken as
#'   the degree of the coefficient to extract: the state variables are
#'   propagated as power series in \code{z = E(0)} truncated after degree
#'   \code{m}, and \code{log([z^m] L(z))} is returned (see
#'   \code{DAISIE_DE_n}).
#' @return the loglikelihood
#' @examples
#'
#' # Select a dataset from a DAISIE package
#'
#' data(Galapagos_datalist)
#' datalist <- Galapagos_datalist
#' brts <- datalist[[9]]$branching_times
#' missnumspec <- datalist[[9]]$missing_species
#' # Define example parameters
#' pars1 <- c(2.546591, 2.678781, 2.678781, 0.009326754, 1.008583)
#'
#' # choose the method to solve the system of differential equations
#' log_likelihood <- DAISIE_DE_logpES(brts = brts,
#'                                   missnumspec = missnumspec,
#'                                    stac = 2,
#'                                    pars1 = pars1,
#'                                    methode = "odeint::runge_kutta_cash_karp54",
#'                                    reltolint = 1e-16,
#'                                    abstolint = 1e-16)
#' @noRd
DAISIE_DE_logpES <- function(brts,
                             missnumspec = 0,
                             pars1,
                             stac,
                             methode = "odeint::runge_kutta_cash_karp54",
                             reltolint = 1e-15,
                             abstolint = 1e-15,
                             power_series = FALSE) {

  if (power_series) {
    return(DAISIE_DE_logpES_series(brts = brts,
                                   missnumspec = missnumspec,
                                   pars1 = pars1,
                                   stac = stac,
                                   methode = methode,
                                   reltolint = reltolint,
                                   abstolint = abstolint))
  }

  if (!(stac %in% c(2, 3, 5, 7, 9))) {
    stop("stac must be 2, 3, 5, 7 or 9 for this function.")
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

  # Initial conditions

  number_of_species <- length(brts) - 1
  rho <- number_of_species / (missnumspec + number_of_species)

  init_D <- 1 #originally rho

  #pES
  initial_conditions1 <- c(DE = init_D, DM2 = 0, DM3 = 0, E = 1 - rho, DA3 = 1)
  interval_name <- "interval2_ES"
  time1 <- c(tp, t1)
  # mainland
  if (stac == 3) {
    initial_conditions1 <- c(DE = init_D, DM2 = 0, DM3 = 1, E = 1 - rho, DA3 = 0)
  } else if (stac == 5) {
    initial_conditions1 <- c(DE = init_D, DM1 = 0, DM2 = 0, DM3 = 0, E = 1 - rho, DA2 = 0, DA3 = 1)
    interval_name <- "interval3_ES"
  } else if (stac == 7) {
    initial_conditions1 <- c(DE = init_D, DM1 = 0, DM2 = 0, DM3 = 1, E = 1 - rho, DA2 = 0, DA3 = 0)
    interval_name <- "interval3_ES"
  } else if (stac == 9) {
    initial_conditions1 <- c(DE = 1, DM2 = 0, DM3 = 0, E = 0, DA3 = 1)
    time1 <- c(tp, t2)
  }

  # Interval [tp, t1] ([tp, t2] for stac 9)
  solution1 <- solve(interval_name, initial_conditions1, time1, 0)
  state1 <- solution1$states[[2]]
  logscale1 <- solution1$logscale[2]

  if (stac == 9) {
    initial_conditions2 <- c(DE  = state1[["DE"]],
                             DM1 = 0,
                             DM2 = state1[["DM2"]],
                             DM3 = state1[["DM3"]],
                             E   = state1[["E"]],
                             DA2 = 0,
                             DA3 = state1[["DA3"]])
    # Interval [t2, t1]
    solution2 <- solve("interval3_ES", initial_conditions2, c(t2, t1), logscale1)
    state2 <- solution2$states[[2]]
    logscale1 <- solution2$logscale[2]
    initial_conditions3 <- c(DA1 = state2[["DA2"]],
                             DM1 = state2[["DM1"]],
                             E   = state2[["E"]])
  } else if (stac == 5 || stac == 7) {
    initial_conditions3 <- c(DA1 = state1[["DA2"]],
                             DM1 = state1[["DM1"]],
                             E   = state1[["E"]])
  } else {
    initial_conditions3 <- c(DA1 = pars1[4] * state1[["DM2"]],
                             DM1 = pars1[4] * state1[["DM2"]],
                             E   = state1[["E"]])
  }

  # Interval [t1, t0]
  solution3 <- solve("interval4", initial_conditions3, c(t1, t0), logscale1)

  # Extract log-likelihood
  return(log(solution3$states[[2]][["DA1"]]) + solution3$logscale[2])
}
