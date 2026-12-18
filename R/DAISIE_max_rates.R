#' Calculates the maximum rates for a Gillespie simulation
#' @description Internal function that updates the all the max rates at time t.
#' @family rate calculations
#'
#' @inheritParams default_params_doc
#'
#' @seealso \code{\link{update_rates}()}
#'
#' @return a named list with the updated effective rates.
#' @keywords internal
update_max_rates <- function(gam,
                             laa,
                             lac,
                             mu,
                             hyper_pars = NULL,
                             extcutoff,
                             K,
                             num_spec,
                             num_immigrants,
                             mainland_n,
                             Amin,
                             Amax,
                             dd_recolonization = FALSE) {

  immig_max_rate <- get_immig_rate(
    gam = gam,
    A = Amax,
    num_spec = num_spec,
    K = K,
    mainland_n = mainland_n,
    num_immigrants = num_immigrants,
    dd_recolonization = dd_recolonization
  )

  # testit::assert(is.numeric(immig_max_rate))
  clado_max_rate <- get_clado_rate(
    lac = lac,
    hyper_pars = hyper_pars,
    num_spec = num_spec,
    K = K,
    A = Amax
  )
  # testit::assert(is.numeric(clado_max_rate))

  ext_max_rate <- get_ext_rate(
    mu = mu,
    hyper_pars = hyper_pars,
    extcutoff = extcutoff,
    num_spec = num_spec,
    A = Amin
  )
  # testit::assert(is.numeric(ext_max_rate) && ext_max_rate >= 0.0)

  ana_max_rate <- get_ana_rate(
    laa = laa,
    num_immigrants = num_immigrants
  )
  # testit::assert(is.numeric(ana_max_rate) && ana_max_rate >= 0.0)

  max_rates <- list(
    ext_max_rate = ext_max_rate,
    immig_max_rate = immig_max_rate,
    ana_max_rate = ana_max_rate,
    clado_max_rate = clado_max_rate
  )
  return(max_rates)
}


#' Get the maximum area
#'
#' @inheritParams default_params_doc
#'
#' @return Numeric maximum area during the simulation.
#'
#' @noRd
#' @author Pedro Neves, Joshua Lambert, Shu Xie
get_global_max_area <- function(total_time,
                                area_pars,
                                peak,
                                island_ontogeny,
                                sea_level) {
  grid <- area_grid(total_time = total_time,
                    area_pars = area_pars,
                    peak = peak,
                    island_ontogeny = island_ontogeny,
                    sea_level = sea_level)
  return(area_range_on_grid(grid)[2])
}

#' Get the minimum area
#'
#' @inheritParams default_params_doc
#'
#' @return Numeric with the minimum area during the simulation
#' @noRd
#'
#' @author Pedro Neves, Joshua Lambert, Shu Xie
get_global_min_area <- function(total_time,
                                area_pars,
                                peak,
                                island_ontogeny,
                                sea_level) {
  grid <- area_grid(total_time = total_time,
                    area_pars = area_pars,
                    peak = peak,
                    island_ontogeny = island_ontogeny,
                    sea_level = sea_level)
  return(area_range_on_grid(grid)[1])
}

# The island area on a grid of times in [0, total_time]. With a sinusoidal
# sea level the area has several local maxima and minima (a local optimizer
# such as optimize() finds only one of them), so the extremes are found on a
# grid with at least 100 points per sea-level cycle, which contains the peak
# of the triangular ontogeny (where the area has a kink), and are then
# refined around every grid point that is a local extreme (see
# area_range_on_grid()).
area_grid <- function(total_time,
                      area_pars,
                      peak,
                      island_ontogeny,
                      sea_level,
                      n_grid = 1000) {
  freq <- area_pars$sea_level_frequency
  if (is.null(freq) || !is.finite(freq)) freq <- 0
  cycles <- freq * total_time / area_pars$total_island_age
  if (!is.finite(cycles)) cycles <- 0
  n_grid <- max(n_grid, ceiling(100 * cycles))
  tt <- seq(0, total_time, length.out = n_grid + 1)
  if (island_ontogeny == 2) {
    t_peak <- area_pars$proportional_peak_t * area_pars$total_island_age
    if (is.finite(t_peak) && t_peak > 0 && t_peak < total_time) {
      tt <- sort(unique(c(tt, t_peak)))
    }
  }
  f <- function(timeval) {
    y <- island_area(timeval,
                     total_time = total_time,
                     area_pars = area_pars,
                     peak = peak,
                     island_ontogeny = island_ontogeny,
                     sea_level = sea_level)
    if (is.finite(y)) y else NA_real_
  }
  a <- vapply(tt, f, numeric(1))
  return(list(t = tt, area = a, f = f))
}

# Minimum and maximum of the island area between the grid points with
# indices from and to (see area_grid()): the extreme values on the grid,
# refined by optimize() between the neighbours of each grid point that is a
# local minimum or maximum, as the area can be smaller or larger between grid
# points.
area_range_on_grid <- function(grid, from = 1, to = length(grid$t)) {
  tt <- grid$t
  a <- grid$area
  idx <- from:to
  if (all(is.na(a[idx]))) {
    return(c(NA_real_, NA_real_))
  }
  lo <- min(a[idx], na.rm = TRUE)
  hi <- max(a[idx], na.rm = TRUE)
  f_max <- function(t) {
    y <- grid$f(t)
    if (is.na(y)) -Inf else y
  }
  f_min <- function(t) {
    y <- grid$f(t)
    if (is.na(y)) Inf else y
  }
  for (i in idx) {
    left <- max(i - 1, from)
    right <- min(i + 1, to)
    if (left == right || is.na(a[i]) || is.na(a[left]) || is.na(a[right])) {
      next
    }
    tol <- 1e-10 * (tt[right] - tt[left])
    if (a[i] >= a[left] && a[i] >= a[right] &&
        (a[i] > a[left] || a[i] > a[right])) {
      opt <- stats::optimize(f_max, c(tt[left], tt[right]), maximum = TRUE,
                             tol = tol)
      hi <- max(hi, opt$objective)
    }
    if (a[i] <= a[left] && a[i] <= a[right] &&
        (a[i] < a[left] || a[i] < a[right])) {
      opt <- stats::optimize(f_min, c(tt[left], tt[right]), tol = tol)
      lo <- min(lo, opt$objective)
    }
  }
  return(c(lo, hi))
}

#' Piecewise area bounds for the thinning of the time-dependent simulation
#'
#' @description Internal function. The time-dependent simulation draws
#' candidate events from an upper bound of the total event rate and accepts
#' them with probability rate / bound (thinning). Using the global minimum and
#' maximum area over the whole simulation for this bound is very wasteful, in
#' particular for island ontogeny, where the area is zero at the start of the
#' island so that the extinction bound is always `extcutoff`. This function
#' splits the simulation time in windows and returns the minimum and maximum
#' area within each window, evaluated on a grid and widened by a small safety
#' margin and clipped to the global bounds.
#'
#' @inheritParams default_params_doc
#' @param n_grid Integer, number of grid intervals on which the area is
#'   evaluated.
#' @param ratio Numeric, a window is extended as long as its maximum area is
#'   at most `ratio` times its minimum area.
#' @param max_windows Integer, upper limit of the number of windows.
#' @param margin Numeric, fraction of the area range within a window by which
#'   the bounds are widened.
#'
#' @return A list with the vectors `end` (end time of each window), `Amin` and
#' `Amax` (area bounds in each window).
#' @keywords internal
#' @noRd
get_area_windows <- function(total_time,
                             area_pars,
                             peak,
                             island_ontogeny,
                             sea_level,
                             Amin,
                             Amax,
                             n_grid = 1000,
                             ratio = 1.5,
                             max_windows = 200,
                             margin = 0.02) {
  grid <- area_grid(total_time = total_time,
                    area_pars = area_pars,
                    peak = peak,
                    island_ontogeny = island_ontogeny,
                    sea_level = sea_level,
                    n_grid = n_grid)
  tt <- grid$t
  a <- grid$area
  tiny <- 1e-3 * Amax

  build <- function(ratio) {
    starts <- 1L
    i <- 1L
    n <- length(tt)
    while (i < n) {
      j <- i + 1L
      lo <- hi <- a[i]
      while (j <= n) {
        lo2 <- min(lo, a[j], na.rm = TRUE)
        hi2 <- max(hi, a[j], na.rm = TRUE)
        if (hi2 > max(ratio * lo2, tiny)) break
        lo <- lo2
        hi <- hi2
        j <- j + 1L
      }
      i <- max(i + 1L, j - 1L)
      starts <- c(starts, i)
    }
    unique(c(starts, n))
  }
  idx <- build(ratio)
  while (length(idx) - 1 > max_windows) {
    ratio <- ratio * 1.5
    idx <- build(ratio)
  }
  nw <- length(idx) - 1
  amin <- amax <- numeric(nw)
  for (w in seq_len(nw)) {
    # the extremes in the window, also between grid points
    range_w <- area_range_on_grid(grid, from = idx[w], to = idx[w + 1])
    if (any(is.na(range_w))) {
      amin[w] <- Amin
      amax[w] <- Amax
    } else {
      pad <- margin * (range_w[2] - range_w[1])
      amin[w] <- max(Amin, range_w[1] - pad)
      amax[w] <- min(Amax, range_w[2] + pad)
    }
  }
  list(end = tt[idx[-1]], Amin = amin, Amax = amax)
}
