#' @name DAISIE_DE_logpEC
#' @title Function to calculate the likelihood of observing an endemic lineage
#' with fixed colonization time. This is valid for infinite K according to the
#' DE equations.
#' @description This function calculates the log-likelihood of observing an
#' endemic lineage with fixed colonization time. This is valid for infinite K
#' according to the DE equations.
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
#' brts <- datalist[[5]]$branching_times
#' missnumspec <- datalist[[5]]$missing_species
#'
#' # Define example parameters
#' pars1 <- c(2.546591, 2.678781, 2.678781, 0.009326754, 1.008583)
#'
#' # choose the method to solve the system of differential equations
#' log_likelihood <- DAISIE_DE_logpEC(brts = brts,
#'                                    missnumspec = missnumspec,
#'                                    pars1 = pars1,
#'                                    stac = 2,
#'                                    methode = "odeint::runge_kutta_cash_karp54",
#'                                    reltolint = 1e-16,
#'                                    abstolint = 1e-16)
#' @noRd

DAISIE_DE_logpEC <- function(brts,
                             missnumspec,
                             stac,
                             pars1,
                             methode = "odeint::runge_kutta_cash_karp54",
                             reltolint = 1e-15,
                             abstolint = 1e-15,
                             power_series = FALSE) {

  if (power_series) {
    return(DAISIE_DE_logpEC_series(brts = brts,
                                   missnumspec = missnumspec,
                                   stac = stac,
                                   pars1 = pars1,
                                   methode = methode,
                                   reltolint = reltolint,
                                   abstolint = abstolint))
  }

  if (!(stac %in% c(2, 3, 6, 7))) {
    stop("stac must be 2, 3, 6 or 7 for this function.")
  }

  t0 <- brts[1]
  t1 <- brts[2]
  t2 <- brts[3]
  tp <- 0
  ti <- sort(brts)
  ti <- ti[1:(length(ti) - 2)]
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

  init_D <- 1 # originally rho

  initial_conditions1   <- c(DE = init_D, DM3 = 0, E = 1 - rho, DA3 = 1)
  if (stac == 3 || stac == 7) {
    initial_conditions1 <- c(DE = init_D, DM3 = 1, E = 1 - rho, DA3 = 0)
  }

  # A single tip branch evaluated at all branching times (comb). Because the
  # rates are constant, every tip branch has the same solution.
  solution0 <- solve("interval2_EC", initial_conditions1, c(0, ti), 0)

  # Time sequences for interval [t2, tp]
  times <- rbind(c(0, ti[1:(length(ti) - 1)]), ti)
  logscale1 <- 0

  for (idx in 1:length(ti)) {
    # Branch from the previous branching time to branching time idx
    solution1 <- solve("interval2_EC", initial_conditions1, times[, idx], logscale1)

    # Join this branch and a tip branch at branching time idx; the
    # likelihood variable DE is the product of the two, so the log scale
    # factors add up
    initial_conditions1 <- c(DE = pars1[1] * solution0$states[[idx + 1]][["DE"]] *
                               solution1$states[[2]][["DE"]],
                             DM3 = 0,
                             E = solution0$states[[idx + 1]][["E"]],
                             DA3 = 1)
    logscale1 <- solution0$logscale[idx + 1] + solution1$logscale[2]
  }

  state0_end <- solution0$states[[length(ti) + 1]]
  # Initial conditions
  if (stac == 6 || stac == 7) {
    initial_conditions2 <- c(DE = initial_conditions1[["DE"]],
                             DM1 = 0,
                             DM2 = initial_conditions1[["DE"]] * state0_end[["DA3"]],
                             DM3 = state0_end[["DM3"]],
                             E = initial_conditions1[["E"]],
                             DA2 = 0,
                             DA3 = state0_end[["DA3"]])
    interval_name <- "interval3_ES"
  } else {
    initial_conditions2 <- c(DE = initial_conditions1[["DE"]],
                             DM2 = initial_conditions1[["DE"]] * state0_end[["DA3"]],
                             DM3 = state0_end[["DM3"]],
                             E = initial_conditions1[["E"]],
                             DA3 = state0_end[["DA3"]])
    interval_name <- "interval2_ES"
  }

  # Interval [t2, t1]
  solution2 <- solve(interval_name, initial_conditions2, c(t2, t1), logscale1)
  state2 <- solution2$states[[2]]

  # Initial conditions
  if (stac == 6 || stac == 7) {
    initial_conditions3 <- c(DA1 = state2[["DA2"]],
                             DM1 = state2[["DM1"]],
                             E   = state2[["E"]])
  } else {
    initial_conditions3 <- c(DA1 = pars1[4] * state2[["DM2"]],
                             DM1 = pars1[4] * state2[["DM2"]],
                             E   = state2[["E"]])
  }

  # Interval [t1, t0]
  solution3 <- solve("interval4", initial_conditions3, c(t1, t0), solution2$logscale[2])

  # Extract log-likelihood
  return(log(solution3$states[[2]][["DA1"]]) + solution3$logscale[2])
}
