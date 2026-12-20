#' Check the likelihood options in CS_version
#'
#' Checks the elements \code{function_to_optimize} and \code{sampling} of
#' \code{CS_version}. Up to version 5.5.9 a misspelt value was ignored without
#' a warning: \code{function_to_optimize = "DAISIE-DE"}, for example, computed
#' the standard DAISIE likelihood, and \code{sampling = "Rho"} gave
#' n-sampling.
#'
#' @param CS_version A numeric value (the model) or a list as created by
#'   \code{\link{create_CS_version}}.
#' @return \code{CS_version}, invisibly. Stops with an error if
#'   \code{function_to_optimize} is not \code{"DAISIE"},
#'   \code{"DAISIE_approx"} or \code{"DAISIE_DE"}, or if \code{sampling} is not
#'   \code{"n"} or \code{"rho"}. Elements that are absent are not checked
#'   (their defaults are \code{"DAISIE"} and \code{"n"}).
#' @keywords internal
check_CS_version <- function(CS_version) {
  if (!is.list(CS_version)) {
    return(invisible(CS_version))
  }
  function_to_optimize <- CS_version$function_to_optimize
  if (!is.null(function_to_optimize) &&
      !is_one_of(function_to_optimize,
                 c("DAISIE", "DAISIE_approx", "DAISIE_DE"))) {
    stop(
      "CS_version$function_to_optimize must be \"DAISIE\", ",
      "\"DAISIE_approx\" or \"DAISIE_DE\", not ",
      deparse(function_to_optimize), "."
    )
  }
  sampling <- CS_version$sampling
  if (!is.null(sampling) && !is_one_of(sampling, c("n", "rho"))) {
    stop(
      "CS_version$sampling must be \"n\" or \"rho\", not ",
      deparse(sampling), "."
    )
  }
  invisible(CS_version)
}

# TRUE if x is a single string that is one of the values
is_one_of <- function(x, values) {
  is.character(x) && length(x) == 1 && !is.na(x) && x %in% values
}

# The sampling of CS_version, "n" if it is not given
CS_version_sampling <- function(CS_version) {
  if (is.list(CS_version) && !is.null(CS_version$sampling)) {
    return(CS_version$sampling)
  }
  "n"
}
