#' Archipelago layout of a DAISIE_A neural network
#'
#' @description Describes the archipelago for which a neural network of
#'   \code{\link{DAISIE_A_NN}()} is trained: the number of islands, which
#'   islands are adjacent and how strongly they are connected, which islands
#'   the mainland reaches, the relative ages of the islands, the number of
#'   divergence steps \code{k} and the size of the mainland pool. One network
#'   is trained per layout; the six rates (\code{lac}, \code{mu}, \code{K},
#'   \code{gam}, \code{alpha}, \code{disp}) are shared by all islands and are
#'   estimated.
#'
#'   Times are measured in units of the age of the oldest island (the
#'   archipelago age): the networks are trained with an archipelago age of 1
#'   and \code{\link{DAISIE_A_NN}()} rescales the data and the estimates.
#'
#' @param n_islands Number of islands (at most 30).
#' @param connectivity Character string (\code{"full"}, \code{"line"},
#'   \code{"ring"}) or a non-negative \code{n_islands} by \code{n_islands}
#'   matrix of relative dispersal weights, as in
#'   \code{\link{DAISIE_A_create_pars}()}. The dispersal rate from island
#'   \eqn{i} to island \eqn{j} is \code{disp} times this weight.
#' @param mainland Non-negative vector of length \code{n_islands} (or a
#'   single number) with the relative colonization weights of the islands:
#'   the colonization rate of island \eqn{i} is \code{gam} times this weight.
#'   Use 0 for islands that the mainland does not reach (default 1 for every
#'   island).
#' @param island_ages Ages of the islands relative to the oldest island (the
#'   largest value is rescaled to 1); \code{NULL} (default) means that all
#'   islands are as old as the archipelago.
#' @param submergence_ages Optional ages at which islands submerged, in the
#'   same units as \code{island_ages} (\code{NA} for islands that still
#'   exist), see \code{\link{DAISIE_A_create_pars}()}.
#' @param k Number of divergence steps (fixed in a network).
#' @param clado_single \code{"bud"} or \code{"split"}, see
#'   \code{\link{DAISIE_A_create_pars}()}.
#' @param M Number of mainland species: one number, or two numbers giving the
#'   range of a network that is trained for different pool sizes (drawn
#'   log-uniformly from this range in the training).
#' @param name Short name of the layout, used in the names of the model files
#'   (letters, digits, \code{_} and \code{-}). Default: the number of
#'   islands, the connectivity type and \code{k}, such as
#'   \code{"n3_line_k2"}.
#'
#' @return An object of class \code{DAISIE_A_nn_layout}.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' # three islands on a line, the mainland reaches only the first one
#' layout <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "line",
#'                              mainland = c(1, 0, 0), k = 2, M = 1000)
#' layout
DAISIE_A_nn_layout <- function(n_islands,
                               connectivity = "full",
                               mainland = 1,
                               island_ages = NULL,
                               submergence_ages = NULL,
                               k = 1,
                               clado_single = "bud",
                               M = 1000,
                               name = NULL) {
  if (length(n_islands) != 1 || !is.numeric(n_islands) || n_islands < 1 ||
      n_islands != round(n_islands) || n_islands > 30) {
    stop("'n_islands' must be a single integer from 1 to 30.")
  }
  n <- as.integer(n_islands)
  if (length(mainland) == 1) mainland <- rep(mainland, n)
  if (!is.numeric(mainland) || length(mainland) != n || any(is.na(mainland)) ||
      any(mainland < 0) || all(mainland == 0)) {
    stop("'mainland' must be non-negative, of length 1 or n_islands, and ",
         "positive for at least one island.")
  }
  if (!is.null(island_ages)) {
    if (!is.numeric(island_ages) || length(island_ages) != n ||
        any(is.na(island_ages)) || any(island_ages <= 0)) {
      stop("'island_ages' must be NULL or a positive vector of length ",
           "n_islands.")
    }
    scale <- max(island_ages)
    island_ages <- island_ages / scale
    if (!is.null(submergence_ages)) {
      submergence_ages <- submergence_ages / scale
    }
    if (all(island_ages == 1)) island_ages <- NULL
  }
  if (!is.null(submergence_ages) && all(is.na(submergence_ages))) {
    submergence_ages <- NULL
  }
  if (length(M) < 1 || length(M) > 2 || !is.numeric(M) || any(is.na(M)) ||
      any(M < 1) || any(M != round(M))) {
    stop("'M' must be one positive integer or a range of two.")
  }
  M <- sort(as.numeric(M))
  if (length(M) == 2 && M[1] == M[2]) M <- M[1]
  # check everything else by creating the parameters once
  pars <- DAISIE_A_create_pars(
    n_islands = n, lac = 1, mu = 1, K = 10, gam = mainland, alpha = 1, k = k,
    disp = 1, connectivity = connectivity, clado_single = clado_single,
    island_ages = island_ages, submergence_ages = submergence_ages
  )
  if (is.null(name)) {
    type <- if (is.character(connectivity)) connectivity else "custom"
    name <- paste0("n", n, "_", type, "_k", pars$k)
  }
  if (!is.character(name) || length(name) != 1 ||
      !grepl("^[A-Za-z0-9_-]+$", name)) {
    stop("'name' must be one string of letters, digits, _ and -.")
  }
  layout <- list(n_islands = n,
                 connectivity = pars$C,
                 mainland = as.numeric(mainland),
                 island_ages = island_ages,
                 submergence_ages = pars$submergence_ages,
                 k = pars$k,
                 clado_single = pars$clado_single,
                 M = M,
                 name = as.character(name))
  class(layout) <- "DAISIE_A_nn_layout"
  layout
}

#' @export
print.DAISIE_A_nn_layout <- function(x, ...) {
  cat("DAISIE_A_NN layout '", x$name, "': ", x$n_islands, " island",
      if (x$n_islands > 1) "s", ", k = ", x$k, ", clado_single = ",
      x$clado_single, ", M = ", paste(x$M, collapse = " to "), "\n", sep = "")
  cat("  colonization weights from the mainland:",
      paste(format(x$mainland), collapse = " "), "\n")
  cat("  relative island ages:",
      if (is.null(x$island_ages)) "all 1" else
        paste(format(x$island_ages), collapse = " "), "\n")
  if (!is.null(x$submergence_ages)) {
    cat("  relative submergence ages:",
        paste(format(x$submergence_ages), collapse = " "), "\n")
  }
  if (x$n_islands > 1) {
    cat("  dispersal weights (row: from, column: to):\n")
    C <- x$connectivity
    dimnames(C) <- list(paste0("  ", seq_len(x$n_islands)),
                        seq_len(x$n_islands))
    print(C)
  }
  invisible(x)
}

#' Test whether two layouts are the same
#'
#' @param a,b Objects of class \code{DAISIE_A_nn_layout}.
#' @param check_M Logical; compare \code{M} too.
#' @return \code{TRUE} or a character vector describing the differences.
#' @keywords internal
DAISIE_A_nn_same_layout <- function(a, b, check_M = TRUE) {
  fields <- c("n_islands", "connectivity", "mainland", "island_ages",
              "submergence_ages", "k", "clado_single")
  if (check_M) fields <- c(fields, "M")
  diff <- character(0)
  for (f in fields) {
    if (!isTRUE(all.equal(a[[f]], b[[f]], check.attributes = FALSE,
                          tolerance = 1e-8))) {
      diff <- c(diff, f)
    }
  }
  if (length(diff) == 0) TRUE else diff
}

#' Names of the parameters estimated by DAISIE_A_NN
#'
#' @return The six parameter names, in the order of the networks.
#' @keywords internal
DAISIE_A_nn_par_names <- function() {
  c("lac", "mu", "K", "gam", "alpha", "disp")
}

#' Lognormal prior of a DAISIE_A neural network
#'
#' @description Every parameter (rates per archipelago age, \code{K}
#'   dimensionless) has an independent lognormal prior; \code{lower} and
#'   \code{upper} are the limits of its central 95 percent interval, i.e.
#'   \eqn{\ln\theta \sim N(\ln\sqrt{LU}, \ln(U/L)/3.92)}, as in the BDR
#'   networks.
#'
#' @param lower,upper Named vectors (names from \code{lac}, \code{mu},
#'   \code{K}, \code{gam}, \code{alpha}, \code{disp}) with the limits of the
#'   central 95 percent intervals; missing names get the defaults.
#' @return A list with \code{par}, \code{lower}, \code{upper},
#'   \code{meanlog} and \code{sdlog}.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' DAISIE_A_nn_prior()
DAISIE_A_nn_prior <- function(lower = NULL, upper = NULL) {
  par <- DAISIE_A_nn_par_names()
  lo <- c(lac = 0.1, mu = 0.1, K = 1, gam = 1e-4, alpha = 0.1, disp = 0.01)
  up <- c(lac = 100, mu = 100, K = 1000, gam = 0.1, alpha = 100, disp = 100)
  if (!is.null(lower)) {
    if (is.null(names(lower)) || !all(names(lower) %in% par)) {
      stop("'lower' must be named with names from ",
           paste(par, collapse = ", "), ".")
    }
    lo[names(lower)] <- lower
  }
  if (!is.null(upper)) {
    if (is.null(names(upper)) || !all(names(upper) %in% par)) {
      stop("'upper' must be named with names from ",
           paste(par, collapse = ", "), ".")
    }
    up[names(upper)] <- upper
  }
  if (any(!is.finite(lo)) || any(!is.finite(up)) || any(lo <= 0) ||
      any(up <= lo)) {
    stop("The prior limits must be positive and finite with lower < upper.")
  }
  list(par = par, lower = lo, upper = up,
       meanlog = log(sqrt(lo * up)),
       sdlog = log(up / lo) / 3.92)
}

#' DAISIE_A parameters of a layout and a parameter vector
#'
#' @param theta Named vector with \code{lac}, \code{mu}, \code{K},
#'   \code{gam}, \code{alpha} and \code{disp} (rates per archipelago age).
#' @param layout A \code{DAISIE_A_nn_layout}.
#' @return A \code{DAISIE_A_pars} object for an archipelago of age 1.
#' @keywords internal
DAISIE_A_nn_pars <- function(theta, layout) {
  theta <- theta[DAISIE_A_nn_par_names()]
  if (any(is.na(theta))) stop("'theta' must have the six named parameters.")
  DAISIE_A_create_pars(
    n_islands = layout$n_islands, lac = theta[["lac"]], mu = theta[["mu"]],
    K = theta[["K"]], gam = theta[["gam"]] * layout$mainland,
    alpha = theta[["alpha"]], k = layout$k, disp = theta[["disp"]],
    connectivity = layout$connectivity, clado_single = layout$clado_single,
    island_ages = layout$island_ages,
    submergence_ages = layout$submergence_ages
  )
}
