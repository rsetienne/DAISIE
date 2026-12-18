#' Simulate one archipelago for the training of a DAISIE_A neural network
#'
#' @description Simulates the DAISIE_A model (not protracted) for all mainland
#'   species of a layout over an archipelago age of 1 and returns the
#'   archipelago datalist, the same as
#'   \code{\link{DAISIE_A_sim_to_datalist}()} of the corresponding replicate
#'   of \code{\link{DAISIE_A_sim}()} (with the same random numbers), but
#'   faster: the mainland species are simulated in one call of the C++ core
#'   and only the phylogenies are built. The simulation is stopped (and
#'   \code{NULL} returned as datalist) when the archipelago gets too many
#'   species or events. The data can be made incomplete at random, as with
#'   \code{\link{DAISIE_A_sim_to_datalist}(prop_missing = 1 -
#'   sampling_fraction, prop_unknown_colonisation = 1 -
#'   colonisation_known)}.
#'
#' @param theta Named vector with \code{lac}, \code{mu}, \code{K},
#'   \code{gam}, \code{alpha} and \code{disp} (rates per archipelago age).
#' @param layout A \code{\link{DAISIE_A_nn_layout}()}.
#' @param M Number of mainland species (default: \code{layout$M}, which must
#'   then be a single number).
#' @param max_species The simulation is stopped as soon as the number of
#'   species alive in the current clade plus the extant species of the
#'   clades simulated before exceeds this number.
#' @param max_events The simulation is stopped after this many events (summed
#'   over the mainland species).
#' @param sampler Event sampler of the C++ core, see
#'   \code{\link{DAISIE_A_sim}()}.
#' @param sampling_fraction Probability that an endemic species is in the
#'   phylogeny (default 1); the others are recorded as missing species with
#'   their islands. At least one species of every clade stays in the
#'   phylogeny.
#' @param colonisation_known Probability that the colonization time of a
#'   clade that consists of one non-endemic species is known (default 1);
#'   otherwise its \code{colonisation_time} is \code{NA}.
#' @param species_range The datalist is made only if the number of extant
#'   species is in this range (default: always); otherwise the status is
#'   \code{"outside"} (this saves the time to build the datalists of the
#'   archipelagos that the training does not use).
#'
#' @return A list with \code{datalist} (\code{NULL} if the simulation was
#'   stopped or outside \code{species_range}), \code{status}
#'   (\code{"ok"}, \code{"stopped"} or \code{"outside"}),
#'   \code{stop_reason} (\code{NA}, \code{"species"} or \code{"events"}),
#'   \code{n_species} (extant species, in the phylogenies or missing; for a
#'   stopped simulation those counted until the stop), \code{n_events} and
#'   \code{M}.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' layout <- DAISIE_A_nn_layout(n_islands = 3, connectivity = "line",
#'                              k = 2, M = 100)
#' set.seed(1)
#' s <- DAISIE_A_nn_simulate(c(lac = 2, mu = 0.5, K = 20, gam = 0.05,
#'                             alpha = 1, disp = 0.5), layout)
#' s$n_species
DAISIE_A_nn_simulate <- function(theta,
                                 layout,
                                 M = layout$M,
                                 max_species = 5000,
                                 max_events = 1e7,
                                 sampler = "tree",
                                 sampling_fraction = 1,
                                 colonisation_known = 1,
                                 species_range = c(0, Inf)) {
  if (!inherits(layout, "DAISIE_A_nn_layout")) {
    stop("'layout' must be made with DAISIE_A_nn_layout().")
  }
  if (length(M) != 1) stop("'M' must be a single number.")
  for (v in list(sampling_fraction, colonisation_known)) {
    if (length(v) != 1 || !is.numeric(v) || is.na(v) || v < 0 || v > 1) {
      stop("'sampling_fraction' and 'colonisation_known' must be ",
           "probabilities.")
    }
  }
  pars <- DAISIE_A_nn_pars(theta, layout)
  cfg <- DAISIE_A_core_cfg(pars, total_time = 1, protracted = FALSE,
                           sampler = sampler)
  cfg$mainland_n <- 1L
  # the species-through-time tables are not needed: record only two rows
  cfg$ages <- c(1, 0)
  cfg$max_total_lineages <- max_species
  cfg$max_total_events <- max_events
  b <- DAISIE_A_call_cpp_batch(cfg, M, names = FALSE)
  out <- list(datalist = NULL, status = if (b$stopped) "stopped" else "ok",
              stop_reason = if (!b$stopped) NA_character_ else
                if (b$n_events > max_events) "events" else "species",
              n_species = b$n_lineages, n_events = b$n_events, M = M)
  if (b$stopped) return(out)
  if (b$n_lineages < species_range[1] || b$n_lineages > species_range[2]) {
    out$status <- "outside"
    return(out)
  }
  present <- vapply(b$results, function(x) nrow(x$spec) > 0, NA)
  entries <- lapply(b$results[present], DAISIE_A_nn_entry, total_time = 1,
                    n = pars$n_islands, prop_missing = 1 - sampling_fraction,
                    prop_unknown_colonisation = 1 - colonisation_known)
  datalist <- c(list(list(island_age = 1,
                          not_present = if (length(entries) > 0)
                            as.integer(M - length(entries)) else M,
                          n_islands = pars$n_islands)),
                entries)
  out$datalist <- datalist
  out
}

#' Datalist entry of one simulated mainland species
#'
#' @description The element of \code{\link{DAISIE_A_sim_to_datalist}()} for
#'   one mainland species with extant descendants, built directly from the
#'   output of the C++ core (as \code{\link{DAISIE_A_create_island}()}
#'   followed by \code{\link{DAISIE_A_sim_to_datalist}()}, but without the
#'   other output).
#'
#' @param core Output of \code{\link{DAISIE_A_call_cpp}()} (not protracted)
#'   with at least one extant lineage (the genealogy with or without column
#'   names).
#' @param total_time Simulation time.
#' @param n Number of islands.
#' @param prop_missing,prop_unknown_colonisation See
#'   \code{\link{DAISIE_A_sim_to_datalist}()}.
#' @return A list with \code{clades}, \code{nonendemic_range} and
#'   \code{missing}.
#' @keywords internal
DAISIE_A_nn_entry <- function(core, total_time, n, prop_missing = 0,
                              prop_unknown_colonisation = 0) {
  spec <- core$spec
  L <- nrow(spec)
  gen <- core$gen
  occ <- spec[, .DA_NFIX + seq_len(n), drop = FALSE]
  # the same strings as DAISIE_A_range_string(), for all rows at once
  range_str <- do.call(paste0, lapply(seq_len(n), function(j) occ[, j]))
  type_str <- ifelse(spec[, .DA_TYPE] == 1, "I", "E")
  clade_of <- spec[, .DA_CLADE]
  clade_ids <- unique(clade_of)
  # columns of the genealogy: 3 time, 4 kind, 6 clade (see .DA_GEN_COLS)
  clade_ids <- clade_ids[order(gen[match(clade_ids, gen[, 6]), 3])]
  roots <- which(gen[, 4] == 1)
  closed <- NULL
  clades <- vector("list", length(clade_ids))
  missing <- character(0)
  for (k in seq_along(clade_ids)) {
    rows <- which(clade_of == clade_ids[k])
    if (length(rows) == 1) {
      # one extant species: the reconstructed tree is its tip (the same
      # result as DAISIE_A_reconstruct_clade(), faster)
      root <- roots[gen[roots, 6] == clade_ids[k]]
      testit::assert(length(root) == 1)
      col_time <- total_time - min(gen[root, 3], total_time)
      nodes <- DAISIE_A_df(node = 1L, parent = 0L, age = 0,
                           range = range_str[rows], type = type_str[rows],
                           species = spec[rows, .DA_ID])
    } else {
      if (is.null(closed)) {
        # close the genealogy: one tip node per extant species
        tip_node <- nrow(gen) + seq_len(L)
        closed <- rbind(gen, cbind(tip_node, spec[, .DA_NODE], total_time, 5,
                                   spec[, .DA_SIDE], spec[, .DA_CLADE],
                                   spec[, .DA_ID], total_time))
        colnames(closed) <- .DA_GEN_COLS
      }
      rec <- DAISIE_A_reconstruct_clade(gen = closed, clade = clade_ids[k],
                                        total_time = total_time,
                                        newick = FALSE)
      nd <- rec$nodes
      tip_rows <- which(!is.na(nd$species))
      r <- rows[match(nd$species[tip_rows], spec[rows, .DA_ID])]
      range <- rep(NA_character_, nrow(nd))
      type <- rep(NA_character_, nrow(nd))
      age <- pmax(0, nd$age)
      range[tip_rows] <- range_str[r]
      type[tip_rows] <- type_str[r]
      age[tip_rows] <- 0
      nodes <- DAISIE_A_df(node = nd$node, parent = nd$parent, age = age,
                           range = range, type = type, species = nd$species)
      col_time <- total_time - rec$col_time
    }
    sampled <- DAISIE_A_sample_clade(
      nodes = nodes, colonisation_time = col_time,
      prop_missing = prop_missing, missing_range_known = TRUE,
      prop_unknown_colonisation = prop_unknown_colonisation)
    missing <- c(missing, sampled$missing)
    clades[[k]] <- list(colonisation_time = sampled$colonisation_time,
                        nodes = sampled$nodes)
  }
  list(clades = clades, nonendemic_range = NA, missing = missing)
}
