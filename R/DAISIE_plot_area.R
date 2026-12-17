#' Plot the area of an island through time
#'
#' Plots the area of an island from its emergence to the present, as used
#' by the time-dependent model (\code{\link{DAISIE_sim_time_dep}()}). The
#' area follows from the island ontogeny, the sea level and the area
#' parameters. The hyperparameters (\code{\link{create_hyper_pars}()}) are
#' not needed: they set how the rates depend on the area, not the area
#' itself.
#'
#' With \code{island_ontogeny = "beta"} the shape of the beta function is
#' chosen such that the area at the present (\code{current_island_age}) is
#' \code{area_pars$current_area}, as in the simulation. With
#' \code{island_ontogeny = "const"} and \code{sea_level = "const"} the area
#' does not change and the model sets it to 1. When the sea level submerges
#' the island, the times at which it is submerged (area 0) and at which it
#' emerges again are found exactly and added to the time points.
#'
#' @param current_island_age Numeric, the age of the island at the present,
#'   that is the time since its emergence (argument \code{time} of
#'   \code{\link{DAISIE_sim_time_dep}()}). It cannot be larger than the total
#'   lifespan of the island, \code{area_pars$total_island_age}.
#' @param island_ontogeny A string describing the type of island ontogeny:
#'   \code{"const"}, \code{"beta"} for a beta function or \code{"triangle"}
#'   for a triangular shape of the area through time.
#' @param sea_level A string describing the type of sea level:
#'   \code{"const"} or \code{"sine"} for a sine function.
#' @param n_points Number of time points at which the area is computed.
#' @param ... Further arguments passed to \code{\link[graphics]{plot}()},
#'   for example \code{main}, \code{col} or \code{lwd}; they replace the
#'   defaults (\code{type = "l"}, the axis labels and
#'   \code{ylim = c(0, max(area))}).
#' @inheritParams default_params_doc
#'
#' @return Invisibly, a data frame with columns \code{time} (the time since
#'   the emergence of the island) and \code{area}.
#' @export
#'
#' @examples
#' area_pars <- create_area_pars(
#'   max_area = 5000,
#'   current_area = 1500,
#'   proportional_peak_t = 0.3,
#'   total_island_age = 12,
#'   sea_level_amplitude = 0,
#'   sea_level_frequency = 0,
#'   island_gradient_angle = 0
#' )
#' DAISIE_plot_area(
#'   current_island_age = 10,
#'   area_pars = area_pars,
#'   island_ontogeny = "beta"
#' )
DAISIE_plot_area <- function(current_island_age,
                             area_pars,
                             island_ontogeny = "beta",
                             sea_level = "const",
                             n_points = 1001,
                             ...) {
  if (!is_island_ontogeny_input(island_ontogeny)) {
    stop("island_ontogeny must be \"const\", \"beta\" or \"triangle\".",
         call. = FALSE)
  }
  if (!is_sea_level_input(sea_level)) {
    stop("sea_level must be \"const\" or \"sine\".", call. = FALSE)
  }
  if (is.null(area_pars) || !are_area_pars(area_pars)) {
    stop("area_pars must be a list as created by create_area_pars().",
         call. = FALSE)
  }
  if (!is.numeric(current_island_age) || length(current_island_age) != 1 ||
      !is.finite(current_island_age) || current_island_age <= 0) {
    stop("current_island_age must be a positive number.", call. = FALSE)
  }
  if (current_island_age > area_pars$total_island_age) {
    stop("current_island_age cannot be larger than ",
         "area_pars$total_island_age.", call. = FALSE)
  }
  if (!is.numeric(n_points) || length(n_points) != 1 || n_points < 2) {
    stop("n_points must be a number of at least 2.", call. = FALSE)
  }
  ontogeny <- translate_island_ontogeny(island_ontogeny)
  sea <- translate_sea_level(sea_level)
  peak_time <- area_pars$proportional_peak_t * area_pars$total_island_age
  if (ontogeny == 2) {
    if (!(area_pars$proportional_peak_t > 0 &&
          peak_time < current_island_age)) {
      stop("With triangular island ontogeny the peak (proportional_peak_t * ",
           "total_island_age) must be after 0 and before the present ",
           "(current_island_age).", call. = FALSE)
    }
    if (area_pars$current_area > area_pars$max_area) {
      stop("With triangular island ontogeny the current area cannot be ",
           "larger than the maximum area.", call. = FALSE)
    }
  }
  peak <- NULL
  if (ontogeny == 1) {
    peak <- calc_peak(total_time = current_island_age, area_pars = area_pars)
  }
  time <- seq(0, current_island_age, length.out = n_points)
  if (ontogeny == 0 && sea == 0) {
    area <- rep(1, length(time))
  } else {
    area_at <- function(t) {
      island_area(timeval = t,
                  total_time = current_island_age,
                  area_pars = area_pars,
                  peak = peak,
                  island_ontogeny = ontogeny,
                  sea_level = sea)
    }
    if (ontogeny == 2) {
      # the kink of the triangular ontogeny
      time <- sort(unique(c(time, peak_time)))
    }
    area <- vapply(time, area_at, numeric(1))
    crossings <- area_zero_crossings(area_at = area_at,
                                     grid = time,
                                     area = area)
    crossings <- setdiff(crossings, time)
    time <- c(time, crossings)
    area <- c(area, rep(0, length(crossings)))
    o <- order(time)
    time <- time[o]
    area <- area[o]
  }
  out <- data.frame(time = time, area = area)
  plot_args <- utils::modifyList(
    list(type = "l",
         xlab = "Time since emergence",
         ylab = "Island area",
         ylim = c(0, max(area))),
    list(...)
  )
  do.call(graphics::plot, c(list(x = time, y = area), plot_args))
  invisible(out)
}

#' Times at which the island area becomes 0 or positive
#'
#' Finds, by bisection, the times between consecutive grid points at which
#' the area changes from positive to 0 or from 0 to positive.
#'
#' @param area_at Function of time returning the area.
#' @param grid Increasing vector of times.
#' @param area The area at the times in \code{grid}.
#'
#' @return Numeric vector of times (the first time with area 0 when the
#'   island is submerged, the last time with area 0 when it emerges).
#' @keywords internal
area_zero_crossings <- function(area_at, grid, area) {
  change <- which(diff(area > 0) != 0)
  vapply(change, function(i) {
    lo <- grid[i]
    hi <- grid[i + 1]
    positive_lo <- area[i] > 0
    for (k in 1:50) {
      m <- (lo + hi) / 2
      if ((area_at(m) > 0) == positive_lo) lo <- m else hi <- m
    }
    if (positive_lo) hi else lo
  }, numeric(1))
}
