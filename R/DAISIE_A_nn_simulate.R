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
#'   species or events.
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
#'
#' @return A list with \code{datalist} (\code{NULL} if the simulation was
#'   stopped), \code{status} (\code{"ok"}, or \code{"stopped"}),
#'   \code{n_species} (extant species; for a stopped simulation those counted
#'   until the stop), \code{n_events} and \code{M}.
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
                                 sampler = "tree") {
  if (!inherits(layout, "DAISIE_A_nn_layout")) {
    stop("'layout' must be made with DAISIE_A_nn_layout().")
  }
  if (length(M) != 1) stop("'M' must be a single number.")
  pars <- DAISIE_A_nn_pars(theta, layout)
  cfg <- DAISIE_A_core_cfg(pars, total_time = 1, protracted = FALSE,
                           sampler = sampler)
  cfg$mainland_n <- 1L
  # the species-through-time tables are not needed: record only two rows
  cfg$ages <- c(1, 0)
  cfg$max_total_lineages <- max_species
  cfg$max_total_events <- max_events
  b <- DAISIE_A_call_cpp_batch(cfg, M)
  out <- list(datalist = NULL, status = if (b$stopped) "stopped" else "ok",
              n_species = b$n_lineages, n_events = b$n_events, M = M)
  if (b$stopped) return(out)
  present <- vapply(b$results, function(x) nrow(x$spec) > 0, NA)
  entries <- lapply(b$results[present], DAISIE_A_nn_entry, total_time = 1,
                    n = pars$n_islands)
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
#'   with at least one extant lineage.
#' @param total_time Simulation time.
#' @param n Number of islands.
#' @return A list with \code{clades}, \code{nonendemic_range} and
#'   \code{missing}.
#' @keywords internal
DAISIE_A_nn_entry <- function(core, total_time, n) {
  spec <- core$spec
  L <- nrow(spec)
  gen <- core$gen
  tip_node <- nrow(gen) + seq_len(L)
  gen <- rbind(gen, cbind(tip_node, spec[, .DA_NODE], total_time, 5,
                          spec[, .DA_SIDE], spec[, .DA_CLADE],
                          spec[, .DA_ID], total_time))
  colnames(gen) <- .DA_GEN_COLS
  occ <- spec[, .DA_NFIX + seq_len(n), drop = FALSE]
  clade_ids <- unique(spec[, .DA_CLADE])
  clade_ids <- clade_ids[order(gen[match(clade_ids, gen[, "clade"]), "time"])]
  clades <- vector("list", length(clade_ids))
  for (k in seq_along(clade_ids)) {
    rows <- which(spec[, .DA_CLADE] == clade_ids[k])
    rec <- DAISIE_A_reconstruct_clade(gen = gen, clade = clade_ids[k],
                                      total_time = total_time,
                                      newick = FALSE)
    nd <- rec$nodes
    tip_rows <- which(!is.na(nd$species))
    r <- rows[match(nd$species[tip_rows], spec[rows, .DA_ID])]
    nodes <- data.frame(
      node = nd$node,
      parent = nd$parent,
      age = pmax(0, nd$age),
      range = NA_character_,
      type = NA_character_,
      species = nd$species,
      stringsAsFactors = FALSE
    )
    nodes$range[tip_rows] <- DAISIE_A_range_string(occ[r, , drop = FALSE])
    nodes$type[tip_rows] <- ifelse(spec[r, .DA_TYPE] == 1, "I", "E")
    nodes$age[tip_rows] <- 0
    clades[[k]] <- list(colonisation_time = total_time - rec$col_time,
                        nodes = nodes)
  }
  list(clades = clades, nonendemic_range = NA, missing = character(0))
}
