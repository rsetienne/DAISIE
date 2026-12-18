#' Convert the final state of an archipelago simulation into output
#'
#' @description Internal function. Closes the genealogy, reconstructs the
#'   phylogeny of every colonization event with extant descendants, and
#'   creates (i) the standard DAISIE output for the archipelago treated as a
#'   single island (via \code{\link{DAISIE_create_island}()}) and (ii) the
#'   archipelago-specific output (ranges, trees, per-island STT).
#'
#' @param core Output of \code{\link{DAISIE_A_sim_core_R}()} or
#'   \code{\link{DAISIE_A_sim_core_cpp}()}.
#' @param total_time Simulation time.
#' @param mainland_n Number of mainland species.
#' @param pars A \code{DAISIE_A_pars} object.
#' @param protracted Logical; with \code{TRUE} the node times are the starts
#'   of divergence (capped so that no node is older than its parent and no
#'   colonization time is younger than the crown of its clade).
#'
#' @return List, see \code{\link{DAISIE_A_sim_core}()}.
#' @keywords internal
DAISIE_A_create_island <- function(core,
                                   total_time,
                                   mainland_n,
                                   pars,
                                   protracted = FALSE) {
  n <- pars$n_islands
  spec <- core$spec
  stt_table <- core$stt_table
  stt_islands <- core$stt_islands
  L <- nrow(spec)
  gen <- core$gen
  colnames(gen) <- .DA_GEN_COLS
  # close the genealogy: one tip node per extant species
  tip_node <- nrow(gen) + seq_len(L)
  if (L > 0) {
    gen <- rbind(gen, cbind(tip_node, spec[, .DA_NODE], total_time, 5,
                            spec[, .DA_SIDE], spec[, .DA_CLADE],
                            spec[, .DA_ID], total_time))
  }
  colnames(gen) <- .DA_GEN_COLS

  type_char <- c("I", "A", "C")
  ana_char <- c(NA, "Immig_parent", "Clado_extinct")
  occ <- spec[, .DA_NFIX + seq_len(n), drop = FALSE]

  # reconstructed trees of all colonization events with extant species
  clade_ids <- unique(spec[, .DA_CLADE])
  clade_ids <- clade_ids[order(gen[match(clade_ids, gen[, "clade"]), "time"])]
  daisie_code <- rep(NA_character_, L)
  daisie_btime <- rep(NA_real_, L)
  daisie_type <- type_char[spec[, .DA_TYPE]]
  clades <- list()
  for (k in seq_along(clade_ids)) {
    rows <- which(spec[, .DA_CLADE] == clade_ids[k])
    rec <- DAISIE_A_reconstruct_clade(
      gen = gen,
      clade = clade_ids[k],
      total_time = total_time
    )
    tip_pos <- match(tip_node[rows], rec$tips)
    spec[rows, .DA_COLT] <- rec$col_time
    mixed <- any(spec[rows, .DA_TYPE] == 1) && any(spec[rows, .DA_TYPE] != 1)
    if (length(rows) > 1) {
      # DAISIE view: all members of a multi-species clade are cladogenetic
      daisie_type[rows] <- "C"
      daisie_code[rows] <- rec$code[tip_pos]
      daisie_btime[rows] <- rec$daisie_btime[tip_pos]
    }
    # tips in the order of the reconstructed tree
    rows_ordered <- rows[order(tip_pos)]
    occ_rows <- occ[rows_ordered, , drop = FALSE]
    tips <- DAISIE_A_df(
      species = spec[rows_ordered, .DA_ID],
      type = type_char[spec[rows_ordered, .DA_TYPE]],
      range = DAISIE_A_range_string(occ_rows),
      range_code = DAISIE_A_range_code(occ_rows),
      n_islands = rowSums(occ_rows),
      row_names_first = TRUE
    )
    clades[[k]] <- list(
      colonisation_time = total_time - rec$col_time,
      crown_age = if (length(rows) > 1) total_time - rec$crown_time else NA,
      branching_times = c(total_time,
                          total_time - rec$col_time,
                          sort(total_time - rec$node_times,
                               decreasing = TRUE)),
      newick = rec$newick,
      nodes = rec$nodes,
      colonisation_time_split = total_time - rec$col_time_split,
      tips = tips,
      mixed = mixed
    )
  }

  # standard DAISIE output, treating the archipelago as one island
  island_spec <- matrix(nrow = 0, ncol = 7)
  if (L > 0) {
    island_spec <- cbind(
      as.character(spec[, .DA_ID]),
      as.character(spec[, .DA_ANC]),
      as.character(spec[, .DA_COLT]),
      daisie_type,
      daisie_code,
      as.character(daisie_btime),
      ana_char[spec[, .DA_ANA] + 1]
    )
  }
  island <- DAISIE_create_island(
    stt_table = stt_table,
    total_time = total_time,
    island_spec = island_spec,
    mainland_n = mainland_n
  )

  # archipelago-specific output
  clade_number <- match(spec[, .DA_CLADE], clade_ids)
  # species ordered by clade and species ID
  ord <- order(clade_number, spec[, .DA_ID])
  spec_ord <- spec[ord, , drop = FALSE]
  occ_ord <- occ[ord, , drop = FALSE]
  species <- DAISIE_A_df(
    species = spec_ord[, .DA_ID],
    mainland_ancestor = spec_ord[, .DA_ANC],
    colonisation_time = total_time - spec_ord[, .DA_COLT],
    type = type_char[spec_ord[, .DA_TYPE]],
    anagenetic_origin = ana_char[spec_ord[, .DA_ANA] + 1],
    range = DAISIE_A_range_string(occ_ord),
    range_code = DAISIE_A_range_code(occ_ord),
    n_islands = rowSums(occ_ord),
    clade = clade_number[ord],
    row_names_first = TRUE
  )
  island$stt_islands <- stt_islands
  island$species <- species
  island$clades <- clades
  if (length(clades) > 0 && any(vapply(clades, function(x) x$mixed,
                                       logical(1)))) {
    island$mixed_clade <- TRUE
  }
  return(island)
}

#' Reconstruct the phylogeny of one colonization event
#'
#' @description Prunes the extinct lineages from the full genealogy of one
#'   colonization event and returns the reconstructed tree, together with the
#'   DAISIE branch codes and branching times of its tips.
#'
#' @param gen Genealogy matrix (closed, i.e. with extant tips).
#' @param clade Clade (colonization event) ID.
#' @param total_time Simulation time.
#' @param newick Logical; if \code{FALSE}, the Newick string is not built
#'   (\code{newick = NA}).
#'
#' @return A list with \code{col_time} (forward colonization time),
#'   \code{crown_time}, \code{node_times} (forward times of the internal
#'   nodes of the reconstructed tree), \code{tips} (genealogy node IDs of the
#'   extant tips), \code{code} and \code{daisie_btime} (forward) per tip,
#'   and \code{newick}.
#' @keywords internal
DAISIE_A_reconstruct_clade <- function(gen, clade, total_time, newick = TRUE) {
  nn <- nrow(gen)
  parent <- gen[, "parent"]
  time <- gen[, "time"]
  kind <- gen[, "kind"]
  side <- gen[, "side"]
  in_clade <- gen[, "clade"] == clade
  root <- which(in_clade & kind == 1)
  testit::assert(length(root) == 1)
  tips <- which(in_clade & kind == 5)
  marked <- rep(FALSE, nn)
  for (u in tips) {
    w <- u
    while (w > 0 && !marked[w]) {
      marked[w] <- TRUE
      w <- parent[w]
    }
  }
  n_marked_children <- rep(0, nn)
  for (u in which(marked & kind != 1)) {
    n_marked_children[parent[u]] <- n_marked_children[parent[u]] + 1
  }
  kept <- rep(FALSE, nn)
  kept[tips] <- TRUE
  kept[which(kind == 2 & n_marked_children == 2)] <- TRUE
  kept_nodes <- which(kept)
  rec_parent <- rep(NA_integer_, nn)
  rec_side <- rep(NA_real_, nn)
  for (u in kept_nodes) {
    w <- u
    repeat {
      p <- parent[w]
      if (kind[p] == 1) {
        rec_parent[u] <- 0L
        break
      }
      if (kept[p]) {
        rec_parent[u] <- p
        rec_side[u] <- side[w]
        break
      }
      w <- p
    }
  }
  crown <- kept_nodes[rec_parent[kept_nodes] == 0]
  testit::assert(length(crown) == 1)
  # reported times (starts of divergence with the protracted option) are
  # capped: no node older than its parent, colonization not younger than the
  # crown
  for (u in kept_nodes) {
    if (u != crown) time[u] <- max(time[u], time[rec_parent[u]])
  }
  time[root] <- min(time[root], time[crown])
  time_split <- gen[, "time_split"]
  # DAISIE branch codes and branching times (the time of the most recent node
  # at which the path to the tip took the B branch; the colonization time if
  # there is none)
  code <- rep(NA_character_, nn)
  last_b <- rep(NA_real_, nn)
  code[crown] <- ""
  last_b[crown] <- time[root]
  for (u in kept_nodes) {
    if (u == crown) next
    p <- rec_parent[u]
    code[u] <- paste0(code[p], ifelse(rec_side[u] == 1, "A", "B"))
    last_b[u] <- if (rec_side[u] == 2) time[p] else last_b[p]
  }
  internal <- kept_nodes[kind[kept_nodes] == 2]
  # Newick representation (tip labels are species IDs, root edge is the stem)
  if (newick) {
    children <- split(kept_nodes[kept_nodes != crown],
                      rec_parent[kept_nodes[kept_nodes != crown]])
    newick_rec <- function(u) {
      bl <- if (u == crown) time[u] - time[root] else
        time[u] - time[rec_parent[u]]
      if (kind[u] == 5) {
        return(paste0(gen[u, "species"], ":", format(bl, digits = 15)))
      }
      ch <- children[[as.character(u)]]
      ch <- ch[order(rec_side[ch])]
      paste0("(", newick_rec(ch[1]), ",", newick_rec(ch[2]), "):",
             format(bl, digits = 15))
    }
    newick <- paste0(newick_rec(crown), ";")
    if (length(tips) == 1) {
      newick <- paste0("(", newick_rec(crown), ");")
    }
  } else {
    newick <- NA_character_
  }
  # node table of the reconstructed tree (crown first, parents before
  # children)
  new_id <- match(kept_nodes, kept_nodes)
  nodes <- DAISIE_A_df(
    node = new_id,
    parent = ifelse(rec_parent[kept_nodes] == 0, 0L,
                    match(rec_parent[kept_nodes], kept_nodes)),
    age = total_time - time[kept_nodes],
    age_split = total_time - time_split[kept_nodes],
    species = ifelse(kind[kept_nodes] == 5, gen[kept_nodes, "species"], NA),
    side = ifelse(rec_parent[kept_nodes] == 0, NA, rec_side[kept_nodes])
  )
  return(list(
    col_time = time[root],
    col_time_split = time_split[root],
    crown_time = time[crown],
    node_times = time[internal],
    tips = tips,
    code = code[tips],
    daisie_btime = last_b[tips],
    newick = newick,
    nodes = nodes
  ))
}

#' Data frame from columns of equal length
#'
#' @description Internal, faster equivalent of
#'   \code{data.frame(..., stringsAsFactors = FALSE)} for the small data
#'   frames of the DAISIE_A output: named atomic columns of equal length,
#'   without names or other attributes. Nothing is checked or converted.
#'
#' @param ... Named columns.
#' @param row_names_first Logical; if \code{TRUE}, the attribute
#'   \code{row.names} comes before \code{class}, as in a data frame that was
#'   reordered with \code{[} and then got \code{rownames(x) <- NULL};
#'   otherwise the order is that of \code{data.frame()}. Only the order of the
#'   attributes differs, so that \code{serialize()} gives the same bytes as
#'   before this function was used.
#' @return A data frame with automatic row names.
#' @keywords internal
DAISIE_A_df <- function(..., row_names_first = FALSE) {
  x <- list(...)
  n <- length(x[[1]])
  row_names <- if (n > 0) c(NA_integer_, -n) else integer(0)
  if (row_names_first) {
    attr(x, "row.names") <- row_names
    class(x) <- "data.frame"
  } else {
    class(x) <- "data.frame"
    attr(x, "row.names") <- row_names
  }
  x
}
