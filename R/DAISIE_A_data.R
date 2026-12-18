#' Convert a simulated archipelago into a datalist for the likelihood
#'
#' @description Converts one replicate of \code{\link{DAISIE_A_sim}()} into
#'   the archipelago datalist format (the input of \code{\link{DAISIE_A_NN}()}).
#'   Optionally, the data are made incomplete at random, as real data often
#'   are: endemic species are removed from the phylogenies and recorded as
#'   missing species (with the islands on which they occur), and the
#'   colonization time of a clade that consists of one non-endemic species is
#'   made unknown (as \code{stac = 1} in DAISIE: the species is known to occur
#'   on the archipelago, but not since when).
#'
#' @param replicate One replicate of the output of
#'   \code{\link{DAISIE_A_sim}()}.
#' @param prop_missing Probability that an endemic species is missing from
#'   the phylogeny (default 0). At least one species of every clade is kept.
#' @param missing_range_known Logical; if \code{FALSE}, the ranges of the
#'   missing species are recorded as unknown (\code{NA}).
#' @param prop_unknown_colonisation Probability that the colonization time of
#'   a clade that consists of one non-endemic species is unknown (default 0);
#'   its \code{colonisation_time} is then \code{NA}.
#'
#' @return Archipelago datalist: a list whose first element has
#'   \code{island_age}, \code{not_present} and \code{n_islands}, and whose
#'   other elements (one per mainland species with species on the
#'   archipelago) have \code{clades} (per colonization event a list with
#'   \code{colonisation_time} (\code{NA} if unknown) and the node table
#'   \code{nodes}, with columns
#'   \code{node}, \code{parent} (0 for the root, parents before children),
#'   \code{age}, \code{range} and \code{type} (tips: \code{"I"}
#'   non-endemic, \code{"E"} endemic) and \code{species}),
#'   \code{nonendemic_range} (\code{NA}) and \code{missing} (the ranges of
#'   the missing species).
#' @family DAISIE_A
#' @export
DAISIE_A_sim_to_datalist <- function(replicate,
                                     prop_missing = 0,
                                     missing_range_known = TRUE,
                                     prop_unknown_colonisation = 0) {
  first <- replicate[[1]]
  datalist <- list(list(island_age = first$island_age,
                        not_present = first$not_present,
                        n_islands = first$n_islands))
  for (k in seq_along(replicate)[-1]) {
    x <- replicate[[k]]
    missing <- character(0)
    clades <- list()
    for (cl in x$clades) {
      nd <- cl$nodes
      tip_rows <- which(!is.na(nd$species))
      tip_match <- match(nd$species[tip_rows], cl$tips$species)
      nodes <- data.frame(
        node = nd$node,
        parent = nd$parent,
        age = pmax(0, nd$age),
        range = NA_character_,
        type = NA_character_,
        species = nd$species,
        stringsAsFactors = FALSE
      )
      nodes$range[tip_rows] <- cl$tips$range[tip_match]
      nodes$type[tip_rows] <- ifelse(cl$tips$type[tip_match] == "I", "I", "E")
      nodes$age[tip_rows] <- 0
      sampled <- DAISIE_A_sample_clade(
        nodes = nodes, colonisation_time = cl$colonisation_time,
        prop_missing = prop_missing, missing_range_known = missing_range_known,
        prop_unknown_colonisation = prop_unknown_colonisation)
      missing <- c(missing, sampled$missing)
      clades[[length(clades) + 1]] <- list(
        colonisation_time = sampled$colonisation_time,
        nodes = sampled$nodes
      )
    }
    datalist[[k]] <- list(clades = clades, nonendemic_range = NA,
                          missing = missing)
  }
  return(datalist)
}

#' Make the data of one clade incomplete at random
#'
#' @description Removes endemic species from the phylogeny of a clade with
#'   probability \code{prop_missing} each (at least one species of the clade
#'   is kept) and records their ranges as missing species; then, for a clade
#'   that consists of one non-endemic species, makes the colonization time
#'   unknown with probability \code{prop_unknown_colonisation}. Random
#'   numbers are drawn only when these probabilities are positive.
#'
#' @param nodes Node table of the clade (tips have \code{species},
#'   \code{range} and \code{type}).
#' @param colonisation_time Colonization time of the clade.
#' @inheritParams DAISIE_A_sim_to_datalist
#' @return A list with \code{nodes}, \code{missing} (ranges of the missing
#'   species, or \code{NA} if \code{missing_range_known = FALSE}) and
#'   \code{colonisation_time}.
#' @keywords internal
DAISIE_A_sample_clade <- function(nodes,
                                  colonisation_time,
                                  prop_missing = 0,
                                  missing_range_known = TRUE,
                                  prop_unknown_colonisation = 0) {
  tip_rows <- which(!is.na(nodes$species))
  missing <- character(0)
  single_nonendemic <- length(tip_rows) == 1 && nodes$type[tip_rows] == "I"
  if (prop_missing > 0) {
    endemic <- tip_rows[nodes$type[tip_rows] == "E"]
    drop <- endemic[stats::runif(length(endemic)) < prop_missing]
    if (length(drop) == length(tip_rows)) drop <- drop[-1]
    if (length(drop) > 0) {
      rng <- nodes$range[drop]
      missing <- if (missing_range_known) rng else
        rep(NA_character_, length(rng))
      nodes <- DAISIE_A_prune_nodes(nodes, setdiff(tip_rows, drop))
    }
  }
  if (prop_unknown_colonisation > 0 && single_nonendemic &&
      stats::runif(1) < prop_unknown_colonisation) {
    colonisation_time <- NA_real_
  }
  list(nodes = nodes, missing = missing,
       colonisation_time = colonisation_time)
}

#' Prune tips from a node table
#'
#' @param nodes Node table (columns \code{node}, \code{parent}, \code{age}
#'   and tip information), with parents before children.
#' @param keep Row numbers of the tips to keep.
#' @return The node table of the reconstructed tree of the kept tips,
#'   renumbered such that parents precede children.
#' @keywords internal
DAISIE_A_prune_nodes <- function(nodes, keep) {
  nodes <- nodes[order(nodes$node), , drop = FALSE]
  nn <- nrow(nodes)
  pos <- stats::setNames(seq_len(nn), nodes$node)
  parent_row <- ifelse(nodes$parent == 0, 0L, pos[as.character(nodes$parent)])
  marked <- rep(FALSE, nn)
  for (r in keep) {
    w <- r
    while (w > 0 && !marked[w]) {
      marked[w] <- TRUE
      w <- parent_row[w]
    }
  }
  n_marked_children <- tabulate(parent_row[marked & parent_row > 0],
                                nbins = nn)
  is_tip <- !(seq_len(nn) %in% parent_row)
  kept <- (is_tip & seq_len(nn) %in% keep) | (n_marked_children == 2)
  kept_rows <- which(kept)
  new_parent <- vapply(kept_rows, function(r) {
    w <- parent_row[r]
    while (w > 0 && !kept[w]) w <- parent_row[w]
    as.integer(w)
  }, integer(1))
  out <- nodes[kept_rows, , drop = FALSE]
  out$parent <- ifelse(new_parent == 0, 0L, match(new_parent, kept_rows))
  out$node <- seq_along(kept_rows)
  rownames(out) <- NULL
  return(out)
}

#' Create a clade for the archipelago likelihood from a phylogeny
#'
#' @description Converts a dated, ultrametric phylogeny (class \code{phylo}
#'   of package ape) of the species of one colonization event, with tip
#'   ranges and endemicity, into the clade format of
#'   archipelago datalist (see \code{\link{DAISIE_A_sim_to_datalist}()}).
#'   Requires the package ape.
#'
#' @param phy A rooted, bifurcating, ultrametric phylogeny with extant tips.
#' @param tip_ranges Named character vector (names are tip labels) with the
#'   range of every tip, e.g. \code{c(sp1 = "110", sp2 = "001")}.
#' @param tip_types Named character vector with \code{"E"} (endemic) or
#'   \code{"I"} (non-endemic) for every tip; default all endemic.
#' @param colonisation_time Colonization time (age) of the clade.
#'
#' @return A clade: list with \code{colonisation_time} and \code{nodes}
#'   (columns \code{node}, \code{parent}, \code{age}, \code{range},
#'   \code{type} and \code{species}, the tip label of a species and
#'   \code{NA} for the internal nodes).
#' @family DAISIE_A
#' @export
DAISIE_A_phylo_to_clade <- function(phy,
                                    tip_ranges,
                                    tip_types = NULL,
                                    colonisation_time) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is needed for DAISIE_A_phylo_to_clade().")
  }
  ntip <- length(phy$tip.label)
  if (is.null(tip_types)) {
    tip_types <- stats::setNames(rep("E", ntip), phy$tip.label)
  }
  depth <- ape::node.depth.edgelength(phy)
  age <- max(depth) - depth
  root <- ntip + 1
  # breadth-first order: parents before children
  order_nodes <- root
  k <- 1
  while (k <= length(order_nodes)) {
    ch <- phy$edge[phy$edge[, 1] == order_nodes[k], 2]
    order_nodes <- c(order_nodes, ch)
    k <- k + 1
  }
  parent_of <- rep(0L, max(phy$edge))
  parent_of[phy$edge[, 2]] <- phy$edge[, 1]
  new_id <- match(seq_len(max(phy$edge)), order_nodes)
  # the new number of the parent of each node (0 for the root); not with
  # ifelse(), whose second vector would miss the root and be shifted
  parent <- integer(length(order_nodes))
  has_parent <- parent_of[order_nodes] != 0
  parent[has_parent] <- new_id[parent_of[order_nodes][has_parent]]
  nodes <- data.frame(
    node = seq_along(order_nodes),
    parent = parent,
    age = pmax(0, age[order_nodes]),
    range = NA_character_,
    type = NA_character_,
    species = NA_character_,
    stringsAsFactors = FALSE
  )
  tips <- order_nodes <= ntip
  labels <- phy$tip.label[order_nodes[tips]]
  # as in the clades of DAISIE_A_sim_to_datalist(): the tips (species) are
  # the nodes with a species (here the tip label)
  nodes$species[tips] <- labels
  nodes$range[tips] <- tip_ranges[labels]
  nodes$type[tips] <- tip_types[labels]
  nodes$age[tips] <- 0
  if (colonisation_time < max(nodes$age)) {
    stop("The colonization time must be older than the crown age.")
  }
  list(colonisation_time = colonisation_time, nodes = nodes)
}

#' Create a clade of one species for the archipelago datalist
#'
#' @description A clade that consists of one species (an endemic or a
#'   non-endemic singleton), in the clade format of the archipelago datalist
#'   (see \code{\link{DAISIE_A_sim_to_datalist}()}). For a non-endemic species
#'   whose colonization time is not known (\code{stac = 1} in DAISIE), use
#'   \code{colonisation_time = NA}.
#'
#' @param range The islands on which the species occurs, as a string of 0
#'   and 1 (island 1 first), e.g. \code{"010"}.
#' @param type \code{"I"} (non-endemic) or \code{"E"} (endemic).
#' @param colonisation_time Colonization time (age) of the clade, or
#'   \code{NA} (only for a non-endemic species) if it is unknown.
#' @return A clade: list with \code{colonisation_time} and \code{nodes}.
#' @family DAISIE_A
#' @export
#' @examples
#' # a non-endemic species on islands 1 and 2 of three, colonization time
#' # unknown
#' DAISIE_A_singleton_clade("110", type = "I", colonisation_time = NA)
DAISIE_A_singleton_clade <- function(range, type = "E", colonisation_time) {
  type <- match.arg(type, c("E", "I"))
  if (!is.character(range) || length(range) != 1 ||
      !grepl("^[01]+$", range) || !grepl("1", range)) {
    stop("'range' must be one string of 0 and 1 with at least one 1.")
  }
  if (length(colonisation_time) != 1 ||
      (!is.na(colonisation_time) && (!is.numeric(colonisation_time) ||
                                       colonisation_time <= 0))) {
    stop("'colonisation_time' must be a positive number or NA.")
  }
  if (is.na(colonisation_time) && type == "E") {
    stop("An unknown colonization time is supported only for a ",
         "non-endemic species.")
  }
  # the species is the tip (species not NA) of the clade
  nodes <- data.frame(node = 1L, parent = 0L, age = 0, range = range,
                      type = type, species = 1L, stringsAsFactors = FALSE)
  list(colonisation_time = as.numeric(colonisation_time), nodes = nodes)
}
