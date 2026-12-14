# Output of the maximum likelihood functions (argument verbose).
#
# The levels are the same for all ML functions (DAISIE_ML(), DAISIE_ML_IW(),
# DAISIE_SR_ML(), DAISIE_MW_ML(), TRAISIE_ml(), DAISIE_A_ML()); each level
# includes the output of the lower levels:
#   -1  nothing (only warnings about problems, such as no convergence)
#    0  the settings (which parameters are optimized and fixed), the
#       loglikelihood at the initial values, the maximum likelihood
#       estimates with the maximum loglikelihood, and the number of
#       parameter sets for which the likelihood could not be computed
#    1  the iterations of the optimizer
#    2  one line per likelihood evaluation: the optimized parameters and the
#       loglikelihood (and why it is -Inf, if the solver failed)
#    3  details of each likelihood evaluation: the loglikelihood of each
#       clade and island, numerical notes, and progress of the computation
# TRUE and FALSE are accepted for compatibility and mean 1 and -1.
#
# Output of levels 0, 2 and 3 is given with message(); the iterations of the
# optimizer (level 1) are printed by DDD::optimizer() with cat().

# State of the current optimization: counts of the parameter sets whose
# loglikelihood was set to -Inf, and the best loglikelihood so far
.DAISIE_ml_state <- new.env(parent = emptyenv())

#' Level of output of an ML function
#'
#' @param verbose The argument verbose of an ML function.
#' @return A number from -1 to 3.
#' @noRd
DAISIE_verbose_level <- function(verbose) {
  if (is.logical(verbose) && length(verbose) == 1 && !is.na(verbose)) {
    return(if (verbose) 1 else -1)
  }
  if (!is.numeric(verbose) || length(verbose) != 1 || is.na(verbose)) {
    stop("verbose must be a single number: -1 (no output), 0, 1, 2 or 3.")
  }
  return(as.numeric(verbose))
}

#' The verbose setting for DDD::optimizer(): its iterations are level 1
#' @noRd
DAISIE_ddd_verbose <- function(verbose) {
  return(as.numeric(isTRUE(verbose >= 1)))
}

#' Message if the level of output is at least level
#' @noRd
DAISIE_verbose_message <- function(verbose, level, ...) {
  if (isTRUE(verbose >= level)) {
    message(...)
  }
  invisible(NULL)
}

#' Start the bookkeeping of an optimization
#' @noRd
DAISIE_ml_problems_reset <- function() {
  .DAISIE_ml_state$solver_failures <- 0
  .DAISIE_ml_state$numerical_problems <- 0
  .DAISIE_ml_state$best <- -Inf
  invisible(NULL)
}

#' Register a parameter set whose loglikelihood is set to -Inf
#'
#' @param type "solver" (the ODE solver failed) or "nan" (the loglikelihood
#'   is NaN or NA).
#' @param verbose Level of output; the parameter set is reported at level 2
#'   and higher.
#' @param detail For a solver failure, the error message.
#' @noRd
DAISIE_ml_problem <- function(type, verbose, detail = NULL) {
  if (type == "solver") {
    n <- .DAISIE_ml_state$solver_failures
    .DAISIE_ml_state$solver_failures <- if (is.null(n)) 1 else n + 1
    DAISIE_verbose_message(
      verbose, 2,
      "The ODE solver failed for this parameter set (", detail,
      "); its loglikelihood is set to -Inf."
    )
  } else {
    n <- .DAISIE_ml_state$numerical_problems
    .DAISIE_ml_state$numerical_problems <- if (is.null(n)) 1 else n + 1
    DAISIE_verbose_message(
      verbose, 2,
      "The loglikelihood of this parameter set could not be computed ",
      "(numerical problems); it is set to -Inf."
    )
  }
  invisible(NULL)
}

#' Report the parameter sets whose loglikelihood was set to -Inf (level 0)
#' @noRd
DAISIE_ml_problems_report <- function(verbose) {
  n_solver <- .DAISIE_ml_state$solver_failures
  n_nan <- .DAISIE_ml_state$numerical_problems
  if (isTRUE(n_solver > 0)) {
    DAISIE_verbose_message(
      verbose, 0,
      "The ODE solver failed for ", n_solver, " parameter set",
      if (n_solver > 1) "s", " during the optimization; ",
      if (n_solver > 1) "their loglikelihoods were" else
        "its loglikelihood was",
      " set to -Inf."
    )
  }
  if (isTRUE(n_nan > 0)) {
    DAISIE_verbose_message(
      verbose, 0,
      "The loglikelihood could not be computed for ", n_nan,
      " parameter set", if (n_nan > 1) "s",
      " during the optimization (numerical problems); ",
      if (n_nan > 1) "they were" else "it was", " set to -Inf."
    )
  }
  invisible(NULL)
}

#' Parameters as "name = value, name = value"
#' @noRd
DAISIE_format_pars <- function(parnames, pars) {
  return(paste(sprintf("%s = %.6g", parnames, pars), collapse = ", "))
}

#' Wrap the function that DDD::optimizer() maximizes, for the output of
#' levels 1 and 2
#'
#' @param fun The loglikelihood function of the optimizer; it is called as
#'   fun(trparsopt = trparsopt, ...).
#' @param parnames Names of the optimized parameters (in the order of
#'   trparsopt).
#' @param verbose Level of output.
#' @param optimmethod The optimization method. DDD::optimizer() prints the
#'   iterations of "simplex" (and the traces of "optim::...", "pso" and
#'   "cmaes"); for "subplex" and "DEoptim", which report nothing during the
#'   optimization, level 1 gives a line each time a better loglikelihood is
#'   found.
#' @param untransform Converts trparsopt to the parameters.
#' @return A function of trparsopt and ... that returns the loglikelihood.
#' @noRd
DAISIE_ml_trace <- function(fun,
                            parnames,
                            verbose,
                            optimmethod,
                            untransform = function(x) x / (1 - x)) {
  report_best <- !is.list(optimmethod) &&
    isTRUE(optimmethod %in% c("subplex", "DEoptim"))
  if (verbose < 1) {
    return(fun)
  }
  function(trparsopt, ...) {
    loglik <- fun(trparsopt = trparsopt, ...)
    value <- suppressWarnings(as.numeric(loglik)[1])
    best <- .DAISIE_ml_state$best
    better <- !is.na(value) && (is.null(best) || value > best)
    if (better) {
      .DAISIE_ml_state$best <- value
    }
    if (verbose >= 2) {
      if (any(trparsopt < 0 | trparsopt > 1, na.rm = TRUE)) {
        # the optimizer tried a point outside the range of the parameters
        # (in the transformed parameters x / (1 + x), outside [0, 1])
        message("Parameter values outside their range: loglik = ",
                format(value, digits = 10))
      } else {
        message(DAISIE_format_pars(parnames, untransform(trparsopt)),
                ": loglik = ", format(value, digits = 10),
                if (better) " (best so far)")
      }
    } else if (report_best && better) {
      message("Best so far: ",
              DAISIE_format_pars(parnames, untransform(trparsopt)),
              ": loglik = ", format(value, digits = 10))
    }
    return(loglik)
  }
}

#' Summary of the maximum likelihood estimates (level 0)
#'
#' @param parnames,pars Names and values of all parameters.
#' @param loglik The maximum loglikelihood.
#' @param verbose Level of output.
#' @noRd
DAISIE_ml_print_estimates <- function(parnames, pars, loglik, verbose) {
  DAISIE_verbose_message(
    verbose, 0,
    "Maximum likelihood parameter estimates: ",
    DAISIE_format_pars(parnames, pars), "\n",
    "Maximum loglikelihood: ", format(loglik, digits = 10)
  )
}

#' Limit the number of steps of the C++ ODE solvers during an optimization
#'
#' @param max_steps The limit, or NULL to keep the current limit.
#' @return The previous limit (to be restored with DAISIE_CS_max_steps()), or
#'   NULL if the limit is not changed.
#' @noRd
DAISIE_ml_set_max_steps <- function(max_steps) {
  if (is.null(max_steps)) {
    return(NULL)
  }
  if (!is.numeric(max_steps) || length(max_steps) != 1 ||
      is.na(max_steps) || max_steps < 1 ||
      max_steps > .Machine$integer.max) {
    stop("max_steps must be NULL or a number from 1 to ",
         .Machine$integer.max, ".")
  }
  old <- DAISIE_CS_max_steps()
  DAISIE_CS_max_steps(max_steps)
  return(old)
}

#' Documentation of the output and the step limit of the maximum likelihood
#' functions
#'
#' @param verbose Level of output during the optimization, the same for all
#'   maximum likelihood functions. Each level includes the output of the
#'   lower levels:
#'   \describe{
#'     \item{\code{-1}}{No output, apart from warnings (e.g. when the
#'       optimization has not converged).}
#'     \item{\code{0} (default)}{The settings (which parameters are optimized
#'       and which are fixed), the loglikelihood at the initial parameter
#'       values, the maximum likelihood estimates with the maximum
#'       loglikelihood, and the number of parameter sets for which the
#'       likelihood could not be computed (because the ODE solver failed, or
#'       because of other numerical problems) and was set to \code{-Inf}.}
#'     \item{\code{1}}{The iterations of the optimizer. With
#'       \code{optimmethod = "simplex"} one line per iteration with the
#'       number of the iteration, the parameters, the loglikelihood and the
#'       step of the simplex (initial, reflect, expand, contract or shrink).
#'       With \code{"subplex"} (and \code{"DEoptim"}), which report nothing
#'       during the optimization, one line each time a higher loglikelihood
#'       is found. At the end the optimizer prints its result.}
#'     \item{\code{2}}{One line per likelihood evaluation with the values of
#'       the optimized parameters and the loglikelihood (marked "best so far"
#'       when it is higher than all previous ones), and the reason when the
#'       loglikelihood is set to \code{-Inf}.}
#'     \item{\code{3}}{Details of each likelihood evaluation: the
#'       loglikelihood of each clade and each island (also when the clades are
#'       computed in parallel), notes on numerical problems, and the progress
#'       of the computation (in \code{\link{DAISIE_ML_IW}()} the number of the
#'       branching time and the size of the system of equations, in
#'       \code{\link{DAISIE_MW_ML}()} a progress bar for the clades of all
#'       archipelagos). Some numerical notes are not shown when they occur in
#'       a parallel worker process.}
#'   }
#'   The output of levels 0, 2 and 3 is given as messages (see
#'   \code{\link{suppressMessages}()}), the iterations of the optimizer are
#'   printed to the console. \code{TRUE} and \code{FALSE} are accepted and mean
#'   \code{1} and \code{-1}.
#' @param max_steps Maximum number of steps (evaluations of the right-hand
#'   side of the differential equations) of the C++ ODE solvers of the
#'   clade-specific likelihood (\code{methode = "odeint::..."}) for one
#'   integration, during the optimization. A parameter set that needs more
#'   steps gets loglikelihood \code{-Inf}, and the optimizer moves on. With
#'   the default, \code{NULL}, the limit set by
#'   \code{\link{DAISIE_CS_max_steps}()} is used (1e6, unless changed). A lower
#'   limit, e.g. \code{1e5}, avoids spending a long time on parameter sets
#'   with very large rates (e.g. cladogenesis and extinction rates of hundreds
#'   per unit of time on an old island with a large K), whose likelihood is
#'   very low anyway. It must be large enough for the parameter sets of
#'   interest: check the number of parameter sets for which the solver failed,
#'   which is reported at \code{verbose >= 0}. The previous limit is restored
#'   at the end. Not used by \code{function_to_optimize = "DAISIE_DE"} and the
#'   deSolve methods (e.g. \code{methode = "lsodes"}).
#' @keywords internal
#' @return Nothing
DAISIE_ML_output_doc <- function(verbose, max_steps) {
  # This function does nothing. It is intended to inherit its parameters'
  # documentation.
}
