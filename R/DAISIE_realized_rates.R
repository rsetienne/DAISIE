# Realized rates of colonization, cladogenesis, anagenesis and extinction in
# the simulations of DAISIE_sim_cr() and DAISIE_sim_time_dep().
#
# With record_events = TRUE the simulation stores, for each replicate, the
# events that happened (decoded from the raw species-through-time table of
# each clade, island or guild, which has one row per event; see
# DAISIE_stt_events()). DAISIE_realized_rates() counts the events in time
# windows and divides them by the time that the lineages at risk spent on the
# island in the window (per-lineage rates), and gives the per-lineage rates of
# the model in the same windows for comparison.

DAISIE_rr_types <- c("colonization", "cladogenesis", "anagenesis",
                     "extinction")

#' Events of a simulation, decoded from its raw species-through-time table
#'
#' @param stt_table The species-through-time table of a simulation core
#'   (columns Time, nI, nA, nC): the first row is the start, each further row
#'   the state after an event, and the last row a copy of the state at the
#'   present (time 0).
#' @return A data frame with one row per event: time (before present), event
#'   (colonization, cladogenesis, anagenesis or extinction), and the number of
#'   species and of immigrant (non-endemic) species just before and just
#'   after the event.
#' @noRd
DAISIE_stt_events <- function(stt_table) {
  stt <- as.matrix(stt_table)
  if (ncol(stt) != 4) {
    stop("Events can only be recorded for one type of species.")
  }
  n <- nrow(stt)
  if (n <= 2) {
    return(data.frame(time = numeric(0), event = character(0),
                      n_spec = numeric(0), n_imm = numeric(0),
                      n_spec_after = numeric(0), n_imm_after = numeric(0),
                      stringsAsFactors = FALSE))
  }
  before <- stt[seq_len(n - 2), , drop = FALSE]
  after <- stt[2:(n - 1), , drop = FALSE]
  d <- after[, 2:4, drop = FALSE] - before[, 2:4, drop = FALSE]
  key <- paste(d[, 1], d[, 2], d[, 3])
  event <- rep(NA_character_, length(key))
  # (change in immigrant, anagenetic and cladogenetic species)
  # colonization by a new species, or recolonization of a non-endemic species
  # (which only resets its colonization time)
  event[key %in% c("1 0 0", "0 0 0")] <- "colonization"
  # extinction of a non-endemic, anagenetic or cladogenetic species; when a
  # clade of two cladogenetic species loses one, the other becomes anagenetic
  event[key %in% c("-1 0 0", "0 -1 0", "0 0 -1", "0 1 -2")] <- "extinction"
  event[key == "-1 1 0"] <- "anagenesis"
  # cladogenesis of a non-endemic, anagenetic or cladogenetic species
  event[key %in% c("-1 0 2", "0 -1 2", "0 0 1")] <- "cladogenesis"
  if (anyNA(event)) {
    stop("Unknown change in the species-through-time table: ",
         key[is.na(event)][1], ".")
  }
  return(data.frame(time = after[, 1],
                    event = event,
                    n_spec = rowSums(before[, 2:4, drop = FALSE]),
                    n_imm = before[, 2],
                    n_spec_after = rowSums(after[, 2:4, drop = FALSE]),
                    n_imm_after = after[, 2],
                    stringsAsFactors = FALSE))
}

#' Event record of one replicate
#'
#' @param units The outputs of the simulation core for the units of the
#'   replicate: the clades (one per mainland species) of a clade-specific
#'   simulation, the island of an island-wide simulation, or the guilds.
#' @param mainland_n The number of mainland species of each unit.
#' @return A list with the events (data frame with the unit, see
#'   DAISIE_stt_events()) and the units (data frame with the number of
#'   mainland species and the numbers of species and immigrants at the
#'   start).
#' @noRd
DAISIE_event_record <- function(units, mainland_n) {
  events <- vector("list", length(units))
  n_spec0 <- numeric(length(units))
  n_imm0 <- numeric(length(units))
  for (u in seq_along(units)) {
    stt <- as.matrix(units[[u]]$stt_table)
    n_spec0[u] <- sum(stt[1, 2:4])
    n_imm0[u] <- stt[1, 2]
    e <- DAISIE_stt_events(stt)
    if (nrow(e) > 0) {
      events[[u]] <- cbind(unit = u, e)
    }
  }
  events <- do.call(rbind, events)
  if (is.null(events)) {
    events <- cbind(unit = integer(0), DAISIE_stt_events(matrix(0, 1, 4)))
  }
  events <- events[order(-events$time), , drop = FALSE]
  rownames(events) <- NULL
  return(list(
    events = events,
    units = data.frame(unit = seq_along(units),
                       mainland_n = rep(mainland_n, length.out = length(units)),
                       n_spec = n_spec0,
                       n_imm = n_imm0)
  ))
}

#' Store the event records in the formatted simulation output
#'
#' @param island_replicates Formatted simulation output.
#' @param records List with the event record of each replicate.
#' @return island_replicates with element event_record in the first element
#'   of each replicate; the settings of the simulation are added later by
#'   DAISIE_add_event_settings().
#' @noRd
DAISIE_attach_event_records <- function(island_replicates, records) {
  for (r in seq_along(island_replicates)) {
    island_replicates[[r]][[1]]$event_record <- records[[r]]
  }
  return(island_replicates)
}

# Adds the settings of the simulation to the event records
DAISIE_add_event_settings <- function(island_replicates, settings) {
  for (r in seq_along(island_replicates)) {
    island_replicates[[r]][[1]]$event_record$settings <- settings
  }
  return(island_replicates)
}

#' Realized rates in a simulation
#'
#' @description Estimates the realized per-lineage rates of colonization,
#'   cladogenesis, anagenesis and extinction in a simulation, by counting the
#'   events in time windows, and gives the per-lineage rates of the model (or
#'   of other parameters, e.g. estimates) in the same windows for comparison.
#'   This shows how the rates change during the history of the island, e.g.
#'   with island ontogeny and sea-level change in the time-dependent model.
#'
#' @details The realized rate of an event type in a window is the number of
#'   such events divided by the time that the lineages at risk spent on the
#'   island in the window (the exposure):
#'   \itemize{
#'     \item colonization: per mainland species (the exposure is the number
#'       of mainland species times the length of the window); colonizations
#'       by species that are already on the island as non-endemics (which
#'       reset their colonization time) are included;
#'     \item cladogenesis and extinction: per island species;
#'     \item anagenesis: per non-endemic (immigrant) species.
#'   }
#'   With the clade-specific (CS) and guild-wise (GW) models the events and
#'   the exposure of all clades or guilds are summed. The model rate in a
#'   window is the expected number of events, i.e. the integral of the total
#'   rate of the model over the window along the simulated history (the
#'   numbers of species and immigrants of each clade through time, and the
#'   island area), divided by the same exposure. With diversity dependence
#'   it includes the factor (1 - N / K) of the realized diversity N. The
#'   realized rate estimates the model rate. If the per-lineage rate is
#'   constant within the window, the number of events n is Poisson
#'   distributed with mean rate times exposure E. The 95\% confidence
#'   interval is the exact (Garwood) interval of a Poisson mean divided by
#'   the exposure: from \code{qgamma(0.025, n) / E} (0 if n = 0) to
#'   \code{qgamma(0.975, n + 1) / E}. It is approximate, because the
#'   exposure itself depends on the events.
#'
#'   The rates are computed for each replicate separately, with windows
#'   chosen for each replicate and rate. A window must be large enough that
#'   the realized rate is not too noisy, but small enough that the rate has
#'   not changed much within it. By default (\code{window = NULL}) the
#'   windows are adaptive: from the island's birth on, each window ends where
#'   the model, with the parameters of the simulation along its history,
#'   expects \code{n_min} events of the type (so that the relative standard
#'   error of the realized rate is about \code{1 / sqrt(n_min)}), or earlier,
#'   before the rate of the model changes by more than \code{max_change}
#'   within the window (relative difference between its maximum and minimum
#'   in the window). The windows are therefore long when there are few
#'   lineages and short when there are many. The boundaries depend on the
#'   model, not on the realized events, so that they do not bias the realized
#'   rates. With \code{method = "tiled"} the windows divide the island age;
#'   with \code{method = "sliding"} they are centred on a regular time grid
#'   (at steps of \code{step}) and overlap, which gives a smoother curve with
#'   correlated points. With a given \code{window} all windows have that
#'   width.
#'
#' @param sims The output of \code{\link{DAISIE_sim_time_dep}()} or
#'   \code{\link{DAISIE_sim_cr}()} simulated with \code{record_events = TRUE}
#'   (all replicates), or one replicate of it.
#' @param window Width of the windows (in units of time), or \code{NULL}
#'   (default) for adaptive windows (see Details). With
#'   \code{method = "tiled"} a given width is adjusted to divide the island
#'   age into equal windows.
#' @param method \code{"tiled"} (default): windows that divide the island
#'   age; \code{"sliding"}: overlapping windows centred at steps of
#'   \code{step}.
#' @param step Distance between the centres of the sliding windows; default
#'   a hundredth of the island age for adaptive windows and a fifth of the
#'   width for a given \code{window}.
#' @param n_min Expected number of events per adaptive window.
#' @param max_change Maximum relative change (range divided by mean) of the
#'   rate of the model within an adaptive window.
#' @param model Parameters for the model rates. \code{NULL} (default): those
#'   of the simulation. A data frame as returned by \code{\link{DAISIE_ML}()}
#'   with columns \code{lambda_c}, \code{mu}, \code{K}, \code{gamma} and
#'   \code{lambda_a}, and for the time-dependent model also \code{d} and
#'   \code{x} (with the island area of the simulation); without \code{d} and
#'   \code{x} the area is constant. One row is used for all replicates, or
#'   one row per replicate. Or a list with element \code{pars} (lambda^c, mu,
#'   K, gamma, lambda^a) and optionally \code{hyper_pars},
#'   \code{area_pars}, \code{island_ontogeny}, \code{sea_level} (otherwise
#'   those of the simulation), or a list of such lists, one per replicate.
#' @param replicates The replicates to use (default all).
#'
#' @return A data frame with one row per replicate, rate and window:
#'   \item{replicate}{the replicate}
#'   \item{rate}{colonization, cladogenesis, anagenesis or extinction}
#'   \item{time_start, time_end, time}{start, end and midpoint of the window,
#'     in time before present (as in the species-through-time tables), so
#'     time_start > time_end}
#'   \item{events}{the number of events of this type in the window}
#'   \item{exposure}{the time spent on the island by the lineages at risk in
#'     the window (summed over lineages)}
#'   \item{realized}{the realized per-lineage rate, events / exposure (NA
#'     without exposure)}
#'   \item{lower, upper}{95\% confidence interval of the realized rate
#'     (exact Poisson interval, see Details)}
#'   \item{expected}{the expected number of events of the model}
#'   \item{model}{the per-lineage rate of the model, expected / exposure}
#'   \item{limited_by}{what set the width of the window: \code{"events"}
#'     (\code{n_min} expected events, or the end of the island age),
#'     \code{"change"} (the change of the rate of the model) or
#'     \code{"user"} (the given \code{window})}
#'   The attribute \code{windows} is a data frame with, per replicate and
#'   rate, the number of windows, their minimum, median and maximum width,
#'   the number of windows limited by the change of the rate, and the minimum
#'   and median number of events that the model (with the parameters of the
#'   simulation) expects in a window.
#'
#' @family realized rates
#' @export
#' @examples
#' area_pars <- create_area_pars(
#'   max_area = 5000, current_area = 1500, proportional_peak_t = 0.3,
#'   total_island_age = 12, sea_level_amplitude = 0,
#'   sea_level_frequency = 0, island_gradient_angle = 0)
#' set.seed(21)
#' sims <- DAISIE_sim_time_dep(
#'   time = 10, M = 200, pars = c(0.15, 1.2, 0.2, 0.01, 0.3),
#'   replicates = 2, area_pars = area_pars,
#'   hyper_pars = create_hyper_pars(d = 0.25, x = 0.15),
#'   island_ontogeny = "beta", sea_level = "const", plot_sims = FALSE,
#'   verbose = FALSE, record_events = TRUE, use_rcpp = TRUE)
#' rr <- DAISIE_realized_rates(sims)
#' attr(rr, "windows")
#' # the realized cladogenesis rate of replicate 1 and the rate of the model
#' clado <- rr[rr$replicate == 1 & rr$rate == "cladogenesis" &
#'               !is.na(rr$realized), ]
#' plot(clado$time, clado$realized, xlim = c(10, 0),
#'      xlab = "Time before present", ylab = "Cladogenesis rate per lineage")
#' lines(clado$time, clado$model, col = "red")
#' # compared with the rates of other parameters, e.g. estimates
#' est <- data.frame(lambda_c = 0.12, mu = 1, K = 0.3, gamma = 0.012,
#'                   lambda_a = 0.25, d = 0.3, x = 0.1)
#' rr_est <- DAISIE_realized_rates(sims, model = est)
#' clado_est <- rr_est[rr_est$replicate == 1 &
#'                       rr_est$rate == "cladogenesis" &
#'                       !is.na(rr_est$realized), ]
#' lines(clado_est$time, clado_est$model, col = "blue")
DAISIE_realized_rates <- function(sims,
                                  window = NULL,
                                  method = c("tiled", "sliding"),
                                  step = NULL,
                                  n_min = 25,
                                  max_change = 0.1,
                                  model = NULL,
                                  replicates = NULL) {
  method <- match.arg(method)
  if (!is.null(sims[[1]]$event_record)) {
    sims <- list(sims)
  }
  has_record <- vapply(sims, function(s) {
    is.list(s) && length(s) > 0 && !is.null(s[[1]]$event_record)
  }, logical(1))
  if (length(sims) == 0 || !all(has_record)) {
    stop("sims must be the output of DAISIE_sim_time_dep() or ",
         "DAISIE_sim_cr() simulated with record_events = TRUE.")
  }
  if (is.null(replicates)) {
    replicates <- seq_along(sims)
  }
  if (!is.null(window) &&
      (!is.numeric(window) || length(window) != 1 || !(window > 0))) {
    stop("window must be NULL or a positive number.")
  }
  models <- DAISIE_rr_models(model, sims, replicates)
  out <- list()
  windows <- list()
  area_cache <- list()
  for (k in seq_along(replicates)) {
    r <- replicates[k]
    rec <- sims[[r]][[1]]$event_record
    true_model <- DAISIE_rr_settings_model(rec$settings)
    res <- DAISIE_rr_replicate(rec = rec,
                               true_model = true_model,
                               model = models[[k]],
                               window = window,
                               method = method,
                               step = step,
                               n_min = n_min,
                               max_change = max_change,
                               area_cache = area_cache)
    area_cache <- res$area_cache
    res$rates$replicate <- r
    res$windows$replicate <- r
    out[[k]] <- res$rates
    windows[[k]] <- res$windows
  }
  out <- do.call(rbind, out)
  out <- out[, c("replicate", "rate", "time_start", "time_end", "time",
                 "events", "exposure", "realized", "lower", "upper",
                 "expected", "model", "limited_by")]
  rownames(out) <- NULL
  windows <- do.call(rbind, windows)
  windows <- windows[, c("replicate", "rate", "n_windows", "width_min",
                         "width_median", "width_max", "n_change",
                         "expected_min", "expected_median")]
  rownames(windows) <- NULL
  attr(out, "windows") <- windows
  return(out)
}

# The model of a simulation, from the settings in its event record
DAISIE_rr_settings_model <- function(settings) {
  return(list(
    pars = settings$pars,
    hyper_pars = settings$hyper_pars,
    area_pars = settings$area_pars,
    island_ontogeny = settings$island_ontogeny,
    sea_level = settings$sea_level,
    peak = settings$peak,
    extcutoff = settings$extcutoff,
    dd_recolonization = settings$dd_recolonization,
    total_time = settings$total_time
  ))
}

# The models for the model rates, one per replicate (see argument model of
# DAISIE_realized_rates())
DAISIE_rr_models <- function(model, sims, replicates) {
  n <- length(replicates)
  base <- lapply(replicates, function(r) {
    DAISIE_rr_settings_model(sims[[r]][[1]]$event_record$settings)
  })
  if (is.null(model)) {
    return(base)
  }
  from_row <- function(row, b) {
    # exact column names ([[ ]]): the output of DAISIE_ML() also has a
    # column df, which row$d would match partially
    cols <- c("lambda_c", "mu", "K", "gamma", "lambda_a")
    if (!all(cols %in% names(row))) {
      stop("model must have the columns lambda_c, mu, K, gamma and lambda_a ",
           "(as returned by DAISIE_ML()).")
    }
    pars <- vapply(cols, function(cl) as.numeric(row[[cl]]), numeric(1))
    if (anyNA(pars)) {
      stop("The parameters in model contain NA (no convergence?).")
    }
    b$pars <- unname(pars)
    if (all(c("d", "x") %in% names(row))) {
      b$hyper_pars <- create_hyper_pars(d = row[["d"]], x = row[["x"]])
    } else {
      # a model without time dependence: constant area
      b$hyper_pars <- create_hyper_pars(d = 0, x = 0)
      b$island_ontogeny <- 0
      b$sea_level <- 0
    }
    return(b)
  }
  from_list <- function(m, b) {
    if (is.null(m$pars) || length(m$pars) != 5) {
      stop("model must contain pars: lambda^c, mu, K, gamma, lambda^a.")
    }
    for (nm in intersect(names(m), c("pars", "hyper_pars", "area_pars",
                                     "island_ontogeny", "sea_level",
                                     "peak"))) {
      b[[nm]] <- m[[nm]]
    }
    b$island_ontogeny <- translate_island_ontogeny(b$island_ontogeny)
    b$sea_level <- translate_sea_level(b$sea_level)
    if (b$island_ontogeny == 1 &&
        (is.null(b$peak) || !is.null(m$area_pars))) {
      b$peak <- calc_peak(b$total_time, b$area_pars)
    }
    return(b)
  }
  if (is.data.frame(model)) {
    if (!(nrow(model) %in% c(1, n))) {
      stop("model must have one row, or one row per replicate.")
    }
    return(lapply(seq_len(n), function(k) {
      from_row(model[if (nrow(model) == 1) 1 else k, , drop = FALSE], base[[k]])
    }))
  }
  if (is.list(model) && !is.null(model$pars)) {
    return(lapply(seq_len(n), function(k) from_list(model, base[[k]])))
  }
  if (is.list(model) && length(model) == n &&
      all(vapply(model, function(m) is.list(m) && !is.null(m$pars),
                 logical(1)))) {
    return(lapply(seq_len(n), function(k) from_list(model[[k]], base[[k]])))
  }
  stop("model must be NULL, a data frame of estimates, a list with pars, ",
       "or a list of such lists (one per replicate).")
}

# The island area as a function of the time since the island's birth
# (vectorized), interpolated from a fine grid. Returns a list with the
# function (fun) and the times at which the island is submerged or emerges
# (breaks): the extinction rate jumps there (to the cutoff at area 0), so
# these times are endpoints of the integration intervals.
DAISIE_rr_area_fun <- function(model) {
  if (model$island_ontogeny == 0 && model$sea_level == 0) {
    return(list(fun = function(s) rep(1, length(s)), breaks = numeric(0)))
  }
  total_time <- model$total_time
  area_at <- function(s) {
    island_area(timeval = s,
                total_time = total_time,
                area_pars = model$area_pars,
                peak = model$peak,
                island_ontogeny = model$island_ontogeny,
                sea_level = model$sea_level)
  }
  grid <- seq(0, total_time, length.out = 20001)
  if (model$island_ontogeny == 2) {
    # the kink of the triangular ontogeny
    peak_time <- model$area_pars$proportional_peak_t *
      model$area_pars$total_island_age
    if (peak_time > 0 && peak_time < total_time) {
      grid <- sort(unique(c(grid, peak_time)))
    }
  }
  area <- vapply(grid, area_at, numeric(1))
  # times at which the area becomes 0 or positive, by bisection
  breaks <- area_zero_crossings(area_at = area_at, grid = grid, area = area)
  grid <- c(grid, breaks)
  area <- c(area, rep(0, length(breaks)))
  o <- order(grid)
  return(list(fun = stats::approxfun(grid[o], area[o], rule = 2, ties = min),
              breaks = breaks))
}

# Total rates (summed over the lineages) of a unit with given numbers of
# species and immigrants, as in update_rates(); vectorized
DAISIE_rr_total_rates <- function(A, n_spec, n_imm, mainland_n, model) {
  lac <- model$pars[1]
  mu <- model$pars[2]
  K <- model$pars[3]
  gam <- model$pars[4]
  laa <- model$pars[5]
  d <- model$hyper_pars$d
  x <- model$hyper_pars$x
  clado <- n_spec * get_clado_rate_per_capita(lac = lac, d = d,
                                              num_spec = n_spec, K = K, A = A)
  ext_pc <- pmax(0, mu * A ^ (-x), na.rm = TRUE)
  if (!is.null(model$extcutoff)) {
    ext_pc <- pmin(ext_pc, model$extcutoff)
  }
  ext <- n_spec * ext_pc
  if (!is.null(model$extcutoff)) {
    ext <- pmin(ext, model$extcutoff)
  }
  ana <- laa * n_imm
  immig_pc <- get_immig_rate_per_capita(gam = gam, num_spec = n_spec, K = K,
                                        A = A)
  if (isTRUE(model$dd_recolonization)) {
    immig <- mainland_n * immig_pc
  } else {
    immig <- (mainland_n - n_imm) * immig_pc + n_imm * gam
  }
  return(cbind(colonization = immig, cladogenesis = clado, anagenesis = ana,
               extinction = ext))
}

# The exposure (lineages at risk) of a unit
DAISIE_rr_exposure <- function(n_spec, n_imm, mainland_n) {
  return(cbind(colonization = mainland_n + 0 * n_spec, cladogenesis = n_spec,
               anagenesis = n_imm, extinction = n_spec))
}

# Realized and model rates of one replicate
DAISIE_rr_replicate <- function(rec,
                                true_model,
                                model,
                                window,
                                method,
                                step,
                                n_min,
                                max_change,
                                area_cache) {
  total_time <- rec$settings$total_time
  events <- rec$events
  units <- rec$units
  # forward time (since the island's birth) of the events
  ev_s <- total_time - events$time

  # A fine grid of intervals on which the state of every unit is constant:
  # the event times and, if the area changes, a regular grid
  area_varies <- !(true_model$island_ontogeny == 0 &&
                     true_model$sea_level == 0) ||
    !(model$island_ontogeny == 0 && model$sea_level == 0)
  get_area <- function(m) {
    key <- paste(deparse(m[c("area_pars", "island_ontogeny", "sea_level",
                             "peak", "total_time")]), collapse = "")
    if (is.null(area_cache[[key]])) {
      area_cache[[key]] <<- DAISIE_rr_area_fun(m)
    }
    area_cache[[key]]
  }
  area_true <- get_area(true_model)
  area_model <- get_area(model)
  grid <- c(0, total_time, ev_s, area_true$breaks, area_model$breaks)
  if (area_varies) {
    grid <- c(grid, seq(0, total_time, length.out = 4001))
  } else {
    grid <- c(grid, seq(0, total_time, length.out = 1001))
  }
  grid <- sort(unique(grid[grid >= 0 & grid <= total_time]))
  mid <- (grid[-1] + grid[-length(grid)]) / 2
  len <- diff(grid)
  A_true <- area_true$fun(mid)
  A_model <- area_model$fun(mid)

  # Sum over the units of the exposure and the total rates at the midpoints
  n_types <- length(DAISIE_rr_types)
  X <- matrix(0, length(mid), n_types, dimnames = list(NULL, DAISIE_rr_types))
  R_true <- X
  R_model <- X
  dynamic <- sort(unique(events$unit))
  static <- units[!(units$unit %in% dynamic), , drop = FALSE]
  if (nrow(static) > 0) {
    groups <- unique(static[, c("mainland_n", "n_spec", "n_imm")])
    for (g in seq_len(nrow(groups))) {
      mult <- sum(static$mainland_n == groups$mainland_n[g] &
                    static$n_spec == groups$n_spec[g] &
                    static$n_imm == groups$n_imm[g])
      ns <- rep(groups$n_spec[g], length(mid))
      ni <- rep(groups$n_imm[g], length(mid))
      X <- X + mult * DAISIE_rr_exposure(ns, ni, groups$mainland_n[g])
      R_true <- R_true + mult * DAISIE_rr_total_rates(
        A_true, ns, ni, groups$mainland_n[g], true_model)
      R_model <- R_model + mult * DAISIE_rr_total_rates(
        A_model, ns, ni, groups$mainland_n[g], model)
    }
  }
  for (u in dynamic) {
    eu <- events[events$unit == u, , drop = FALSE]
    eu <- eu[order(-eu$time), , drop = FALSE]
    su <- total_time - eu$time
    # state at each midpoint: the start, or the state after the last event
    idx <- findInterval(mid, su)
    ns <- c(units$n_spec[u], eu$n_spec_after)[idx + 1]
    ni <- c(units$n_imm[u], eu$n_imm_after)[idx + 1]
    m_u <- units$mainland_n[u]
    X <- X + DAISIE_rr_exposure(ns, ni, m_u)
    R_true <- R_true + DAISIE_rr_total_rates(A_true, ns, ni, m_u, true_model)
    R_model <- R_model + DAISIE_rr_total_rates(A_model, ns, ni, m_u, model)
  }
  # cumulative integrals at the grid points
  cum <- function(v) c(0, cumsum(v * len))
  integral <- function(v, a, b) {
    cv <- cum(v)
    stats::approx(grid, cv, xout = b, rule = 2)$y -
      stats::approx(grid, cv, xout = a, rule = 2)$y
  }

  rates <- list()
  win_info <- list()
  for (e in DAISIE_rr_types) {
    s_e <- sort(ev_s[events$event == e])
    x_e <- X[, e]
    r_true <- ifelse(x_e > 0, R_true[, e] / x_e, NA)
    if (is.null(window)) {
      if (method == "tiled") {
        w <- DAISIE_rr_adaptive_tiled(grid = grid, x = x_e, R = R_true[, e],
                                      r = r_true, n_min = n_min,
                                      max_change = max_change)
      } else {
        w <- DAISIE_rr_adaptive_sliding(
          grid = grid, x = x_e, R = R_true[, e], r = r_true, n_min = n_min,
          max_change = max_change,
          step = if (is.null(step)) total_time / 100 else step)
      }
      a <- w$a
      b <- w$b
      limited <- w$limited
    } else {
      n_win <- max(1, round(total_time / window))
      width <- total_time / n_win
      if (method == "tiled") {
        a <- (seq_len(n_win) - 1) * width
        b <- seq_len(n_win) * width
        b[length(b)] <- total_time
      } else {
        width <- min(window, total_time)
        st <- if (is.null(step)) width / 5 else step
        centres <- seq(width / 2, total_time - width / 2 + 1e-12 * total_time,
                       by = st)
        a <- centres - width / 2
        b <- centres + width / 2
      }
      limited <- rep("user", length(a))
    }
    n_ev <- findInterval(b, s_e, left.open = TRUE) -
      findInterval(a, s_e, left.open = TRUE)
    expo <- integral(x_e, a, b)
    expected <- integral(R_model[, e], a, b)
    expected_true <- integral(R_true[, e], a, b)
    has <- expo > 0
    realized <- ifelse(has, n_ev / expo, NA)
    lower <- ifelse(has, ifelse(n_ev > 0, stats::qgamma(0.025, n_ev), 0) / expo,
                    NA)
    upper <- ifelse(has, stats::qgamma(0.975, n_ev + 1) / expo, NA)
    rates[[e]] <- data.frame(rate = e,
                             time_start = total_time - a,
                             time_end = total_time - b,
                             time = total_time - (a + b) / 2,
                             events = n_ev,
                             exposure = expo,
                             realized = realized,
                             lower = lower,
                             upper = upper,
                             expected = expected,
                             model = ifelse(has, expected / expo, NA),
                             limited_by = limited,
                             stringsAsFactors = FALSE)
    width <- b - a
    win_info[[e]] <- data.frame(
      rate = e,
      n_windows = length(a),
      width_min = min(width),
      width_median = stats::median(width),
      width_max = max(width),
      n_change = sum(limited == "change"),
      expected_min = if (any(has)) min(expected_true[has]) else NA,
      expected_median = if (any(has)) stats::median(expected_true[has]) else NA,
      stringsAsFactors = FALSE)
  }
  return(list(rates = do.call(rbind, rates),
              windows = do.call(rbind, win_info),
              area_cache = area_cache))
}

# Relative range of the rate r of the model, (max - min) / mean (weighted by
# the exposure x), over the grid intervals i to j (a vector of end points j
# for the same start i); 0 without exposure
DAISIE_rr_rel_range <- function(i, j, r_hi, r_lo, c_w, c_rw) {
  n <- max(j) - i + 1
  cmax <- cummax(r_hi[i:max(j)])[j - i + 1]
  cmin <- cummin(r_lo[i:max(j)])[j - i + 1]
  wsum <- c_w[j + 1] - c_w[i]
  r_mean <- (c_rw[j + 1] - c_rw[i]) / wsum
  ok <- wsum > 0 & is.finite(cmax) & is.finite(cmin) & r_mean > 0
  return(ifelse(ok, (cmax - cmin) / r_mean, 0))
}

# Adaptive windows that divide the island age (see DAISIE_realized_rates()):
# from the island's birth on, each window ends where the model (with the
# parameters of the simulation, along its history) expects n_min events, or
# earlier, before the rate of the model has changed by more than max_change
# (relative range) within the window. The boundaries are on the grid; they
# depend on the model, not on the realized events, so that the realized
# rates are not biased by the choice of the windows. A last window with
# fewer than n_min / 2 expected events is merged with the one before it if
# the rate changes little enough.
DAISIE_rr_adaptive_tiled <- function(grid, x, R, r, n_min, max_change) {
  n_int <- length(grid) - 1
  len <- diff(grid)
  L <- c(0, cumsum(R * len))
  use <- !is.na(r) & x > 0
  c_w <- c(0, cumsum(ifelse(use, x * len, 0)))
  c_rw <- c(0, cumsum(ifelse(use, r * x * len, 0)))
  r_hi <- ifelse(use, r, -Inf)
  r_lo <- ifelse(use, r, Inf)
  starts <- integer(0)
  ends <- integer(0)
  limited <- character(0)
  i <- 1
  while (i <= n_int) {
    # first grid point at which the expected number reaches n_min
    k <- findInterval(L[i] + n_min, L, left.open = TRUE) + 1
    reached <- k <= n_int + 1
    j <- if (reached) max(i, k - 1) else n_int
    rel <- DAISIE_rr_rel_range(i, i:j, r_hi, r_lo, c_w, c_rw)
    viol <- which(rel > max_change)
    if (length(viol) > 0) {
      end <- i + max(1, viol[1] - 1) - 1
      lim <- "change"
    } else {
      end <- j
      lim <- if (reached) "events" else "end"
    }
    starts <- c(starts, i)
    ends <- c(ends, end)
    limited <- c(limited, lim)
    i <- end + 1
  }
  m <- length(starts)
  if (m > 1 && limited[m] == "end" &&
      L[ends[m] + 1] - L[starts[m]] < n_min / 2) {
    rel <- DAISIE_rr_rel_range(starts[m - 1], ends[m], r_hi, r_lo, c_w, c_rw)
    if (rel <= max_change) {
      ends[m - 1] <- ends[m]
      starts <- starts[-m]
      ends <- ends[-m]
      limited <- limited[-m]
    }
  }
  limited[limited == "end"] <- "events"
  return(list(a = grid[starts], b = grid[ends + 1], limited = limited))
}

# The first time at which the expected number of events L (cumulative, at
# the times grid) reaches v; 0 if v <= 0, the end of grid if v > the total
DAISIE_rr_t_first <- function(v, grid, L) {
  k <- findInterval(v, L, left.open = TRUE) + 1
  if (k > length(L)) return(grid[length(grid)])
  if (k <= 1) return(0)
  grid[k - 1] + (v - L[k - 1]) / (L[k] - L[k - 1]) * (grid[k] - grid[k - 1])
}

# The last time at which the expected number of events L (cumulative, at the
# times grid) is v; 0 if v < 0, the end of grid if v >= the total
DAISIE_rr_t_last <- function(v, grid, L) {
  k <- findInterval(v, L)
  if (k >= length(L)) return(grid[length(grid)])
  if (k < 1) return(0)
  grid[k] + (v - L[k]) / (L[k + 1] - L[k]) * (grid[k + 1] - grid[k])
}

# Adaptive sliding windows: centred at steps of step, each with n_min
# expected events of the model (half before and half after the centre, as
# far as the island age allows), shrunk symmetrically around the centre when
# the rate of the model changes by more than max_change within the window
DAISIE_rr_adaptive_sliding <- function(grid, x, R, r, n_min, max_change,
                                       step) {
  total_time <- grid[length(grid)]
  len <- diff(grid)
  L <- c(0, cumsum(R * len))
  use <- !is.na(r) & x > 0
  c_w <- c(0, cumsum(ifelse(use, x * len, 0)))
  c_rw <- c(0, cumsum(ifelse(use, r * x * len, 0)))
  r_hi <- ifelse(use, r, -Inf)
  r_lo <- ifelse(use, r, Inf)
  t_first <- function(v) DAISIE_rr_t_first(v, grid, L)
  t_last <- function(v) DAISIE_rr_t_last(v, grid, L)
  rel_range <- function(a, b) {
    i <- max(1, findInterval(a, grid, rightmost.closed = TRUE))
    j <- max(i, min(length(len), findInterval(b, grid, left.open = TRUE)))
    DAISIE_rr_rel_range(i, j, r_hi, r_lo, c_w, c_rw)
  }
  centres <- seq(step / 2, total_time, by = step)
  a <- numeric(length(centres))
  b <- numeric(length(centres))
  limited <- character(length(centres))
  L_total <- L[length(L)]
  for (k in seq_along(centres)) {
    c0 <- centres[k]
    Lc <- stats::approx(grid, L, xout = c0)$y
    lo <- Lc - n_min / 2
    hi <- Lc + n_min / 2
    if (lo < 0) {
      hi <- min(L_total, hi - lo)
      lo <- 0
    }
    if (hi > L_total) {
      lo <- max(0, lo - (hi - L_total))
      hi <- L_total
    }
    ak <- min(c0, t_last(lo))
    bk <- max(c0, t_first(hi))
    lim <- "events"
    if (rel_range(ak, bk) > max_change) {
      # largest symmetric window around the centre that passes
      hw_hi <- max(c0 - ak, bk - c0)
      hw_lo <- 0
      for (it in 1:30) {
        hw <- (hw_lo + hw_hi) / 2
        if (rel_range(max(ak, c0 - hw), min(bk, c0 + hw)) > max_change) {
          hw_hi <- hw
        } else {
          hw_lo <- hw
        }
      }
      ak <- max(ak, c0 - hw_lo)
      bk <- min(bk, c0 + hw_lo)
      if (bk <= ak) {
        ak <- max(0, c0 - step / 2)
        bk <- min(total_time, c0 + step / 2)
      }
      lim <- "change"
    }
    a[k] <- ak
    b[k] <- bk
    limited[k] <- lim
  }
  return(list(a = a, b = b, limited = limited))
}
