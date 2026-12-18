#' @name DAISIE_DE_logp0
#' @title Log-likelihood of a mainland species that colonizes the island
#' but leaves no descendants. This is valid for infinite K according to the DE
#' equations.
#' @description
#' Computes the log-likelihood of a colonization event where a mainland species
#' arrives on the island but does not leave any surviving descendants. This is
#' valid for infinite K according to the DE equations.
#' @inheritParams default_params_doc
#' @return the loglikelihood
#' @examples
#' # Example model parameters
#' pars1 <- c(2.546591, 2.678781, 2.678781, 0.009326754, 1.008583)
#'
#' # Compute log-likelihood
#' log_likelihood <- DAISIE_DE_logp0(island_age = 4,
#'                                  pars1 = pars1,
#'                                  methode = "odeint::runge_kutta_cash_karp54",
#'                                  reltolint = 1E-12,
#'                                  abstolint = 1E-12)
#' @noRd

DAISIE_DE_logp0 <- function(island_age,
                            pars1,
                            methode = "odeint::runge_kutta_cash_karp54",
                            reltolint = 1e-15,
                            abstolint = 1e-15) {
  # Interval [tp, t0]: no colonist present
  solution0 <- DAISIE_DE_solve_scaled(interval_name = "interval4",
                                      initial_conditions = c(DA1 = 1, DM1 = 0, E = 0),
                                      time = c(0, island_age),
                                      parameter = pars1,
                                      methode = methode,
                                      atol = abstolint,
                                      rtol = reltolint)
  return(log(solution0$states[[2]][["DA1"]]) + solution0$logscale[2])
}
