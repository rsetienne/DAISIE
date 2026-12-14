# Failures of the ODE solvers in maximum likelihood estimation.
#
# For some parameter values an integration of the likelihood equations fails:
# the equations become so stiff, or the probabilities so small, that the
# solver needs too many steps or cannot find a step size. The likelihood of
# such a parameter set is then effectively 0 (far below the resolution of the
# ODE solution). Inside a maximum likelihood optimization such a parameter set
# therefore gets the loglikelihood -Inf, so that the optimizer moves away from
# it, instead of the whole optimization stopping with an error. Outside an
# optimization (e.g. DAISIE_loglik_all()) the error is kept, because it tells
# the user that the value could not be computed.

# The messages of a failed integration:
#   C++ solvers of DAISIE (CS, time-dependent): "... too many steps"
#   boost::odeint (IW, DE, TRAISIE): "Max number of iterations exceeded"
#   stiff solver of DAISIE (odeint::rosenbrock4): "step size underflow",
#     "singular matrix in banded LU"
#   DAISIE_A: "maximum number of integration steps reached"
#   deSolve (via DAISIE_ode()): "the ODE solver failed"
DAISIE_solver_failure_pattern <- paste(
  "too many steps",
  "Max number of iterations exceeded",
  "step size underflow",
  "singular matrix in banded LU",
  "maximum number of integration steps",
  "the ODE solver failed",
  sep = "|"
)

#' Evaluate a loglikelihood inside a maximum likelihood optimization
#'
#' @param expr The call that computes the loglikelihood.
#' @param verbose Level of output of the ML function (see
#'   DAISIE_ml_output.R): a failure is reported at level 2 and higher, and
#'   counted for the summary at the end of the optimization (level 0).
#' @return The loglikelihood; -Inf if the ODE solver failed (see
#'   \code{DAISIE_solver_failure_pattern}). Any other error is passed on.
#' @noRd
DAISIE_loglik_for_optimizer <- function(expr, verbose = 0) {
  tryCatch(
    expr,
    error = function(e) {
      msg <- conditionMessage(e)
      if (grepl(DAISIE_solver_failure_pattern, msg)) {
        DAISIE_ml_problem("solver", verbose = verbose,
                          detail = sub("\n.*", "", msg))
        return(-Inf)
      }
      stop(e)
    }
  )
}

#' deSolve::ode() that stops when the integration failed
#'
#' @description deSolve::ode() does not stop when an integration fails (e.g.
#'   more than maxsteps steps): it gives warnings and returns the state where
#'   it stopped, before the last requested time, in the last row of its
#'   output, or fewer rows. The DAISIE likelihoods would use that state as if
#'   it were the solution at the last time. This wrapper stops with an error
#'   instead.
#' @param y,times The initial state and the times, as in deSolve::ode().
#' @param ... Further arguments for deSolve::ode().
#' @return The output of deSolve::ode().
#' @noRd
DAISIE_ode <- function(y, times, ...) {
  out <- deSolve::ode(y = y, times = times, ...)
  istate <- attr(out, "istate")
  n <- nrow(out)
  if ((length(istate) > 0 && !is.na(istate[1]) && istate[1] < 0) ||
      n < length(times) ||
      !isTRUE(out[n, 1] == times[length(times)])) {
    stop(
      "the ODE solver failed: deSolve stopped at t = ", format(out[n, 1]),
      " instead of t = ", format(times[length(times)]),
      if (length(istate) > 0 && !is.na(istate[1])) {
        paste0(" (istate ", istate[1], ")")
      },
      call. = FALSE
    )
  }
  out
}
