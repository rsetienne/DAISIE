# Summary statistics of an archipelago dataset: the input of the neural
# networks of DAISIE_A_NN(). Base R only. All times are divided by the age
# of the archipelago (datalist[[1]]$island_age), so that the statistics do not
# depend on the time unit. With n islands there are 96 + 6 n + n (n - 1) / 2
# numbers (117 for 3 islands): 90 + 5 n + n (n - 1) / 2 of the data in the
# phylogenies (the first groups below) and n + 6 on the incomplete sampling (the
# last group). A model trained on complete data uses only the first part.
#
#   group                     how many  what
#   size and pool             6         log M, log(1 + mainland species present), the fraction present,
#                                       log(1 + species), log(1 + clades), log(1 + clades with 2 or more species)
#   types                     7         fractions of non-endemic species, of endemics in single-species clades and
#                                       in larger clades, fraction of clades with both types, log(1 + non-endemics),
#                                       log(1 + endemics), fraction of the present mainland species with more than
#                                       one clade (recolonization)
#   ranges                    n + 2     fraction of the species on exactly 1, 2, ..., n islands, mean range size
#                                       (divided by n) of the endemic and of the non-endemic species
#   islands                   4 n       per island: log(1 + species), log(1 + non-endemics), log(1 + single-island
#                                       endemics), log(1 + clades with species on the island)
#   pairs of islands          n(n-1)/2  log(1 + species on both islands)
#   clade sizes               6         quantiles 50, 75, 90 and maximum of log(clade size), fraction of
#                                       single-species clades, log of the mean clade size
#   colonization times        6         quantiles 10, 25, 50, 75, 90 and mean
#   crown ages                3         median and maximum crown age, mean of crown age / colonization time
#   branching times           13        12 quantiles of the ages of the nodes (all clades), log(1 + nodes)
#   lineages through time     20        log(1 + lineages) at 20 equally spaced ages, with the stems of the clades
#   terminal branches         7         quantiles 10, 25, 50, 75, 90, mean and standard deviation
#   internal branches         7         the same
#   stems                     2         median and mean of colonization time minus crown age
#   ranges in the phylogenies 6         over the nodes: fractions with daughter clades on disjoint and on nested
#                                       sets of islands, mean Jaccard similarity of these sets; over the cherries:
#                                       fractions with both species on the same single island, with disjoint
#                                       ranges, and with one endemic and one non-endemic species
#   flags                     4         has a clade with 2 or more species, has non-endemic species, has endemic
#                                       species, has species on more than one island
#   carrying capacity         1         log of the largest number of species of one mainland species on one island
#   incomplete sampling       n + 6     log(1 + missing species), log((species in the phylogenies + missing) / species in
#                                       the phylogenies), fraction of the present mainland species with missing species,
#                                       per island log(1 + missing species), log(1 + non-endemic single-species clades
#                                       with an unknown colonization time) and their fraction of all non-endemic
#                                       single-species clades, log of the largest number of species of one mainland
#                                       species on one island with the missing species
#
# Missing species are endemic species that are not in the phylogenies; the islands on which they occur must be known
# (the element `missing` of a datalist entry: their ranges). A non-endemic single-species clade may have an unknown
# colonization time (colonisation_time NA, stac 1 in DAISIE). The colonization times, the stems and the lineages through
# time use the known colonization times only. A quantity that does not exist (no clade with two or more species) is set
# to 0; the flags tell the network.

#' Names of the summary statistics of DAISIE_A_NN
#'
#' @param n_islands Number of islands.
#' @param sampling Logical; include the statistics of the incomplete sampling
#'   (\code{n + 6} more).
#' @return Character vector of length \code{90 + 5 n + n (n - 1) / 2}, plus
#'   \code{n + 6} with \code{sampling = TRUE}.
#' @keywords internal
DAISIE_A_nn_feature_names <- function(n_islands, sampling = TRUE) {
  n <- as.integer(n_islands)
  pairs <- if (n > 1) {
    cmb <- utils::combn(n, 2)
    paste0("pair_", cmb[1, ], "_", cmb[2, ])
  } else {
    character(0)
  }
  c("logM", "log_present", "frac_present", "log_species", "log_clades",
    "log_clades_multi",
    "frac_I", "frac_E_single", "frac_E_clade", "frac_clades_mixed", "log_I",
    "log_E", "frac_present_multi_clade",
    paste0("range_frac_", seq_len(n)), "range_mean_E", "range_mean_I",
    as.vector(t(outer(paste0("isl", seq_len(n), "_"),
                      c("log_species", "log_I", "log_SIE", "log_clades"),
                      paste0))),
    pairs,
    "size_q50", "size_q75", "size_q90", "size_max", "frac_single",
    "size_mean",
    paste0("col_q", c(10, 25, 50, 75, 90)), "col_mean",
    "crown_q50", "crown_max", "crown_frac_mean",
    paste0("bt_q", c(0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)),
    "log_nodes",
    paste0("ltt", 1:20),
    paste0("term_q", c(10, 25, 50, 75, 90)), "term_mean", "term_sd",
    paste0("inter_q", c(10, 25, 50, 75, 90)), "inter_mean", "inter_sd",
    "stem_q50", "stem_mean",
    "node_frac_disjoint", "node_frac_nested", "node_mean_jaccard",
    "cherry_frac_same_island", "cherry_frac_disjoint", "cherry_frac_I_E",
    "has_multi", "has_I", "has_E", "has_widespread",
    "log_maxcount",
    if (sampling) {
      c("log_missing", "log_missing_ratio", "frac_present_missing",
        paste0("isl", seq_len(n), "_log_missing"), "log_I_unknown",
        "frac_I_unknown", "log_maxcount_all")
    })
}

#' Summary statistics that are (logs of) counts
#'
#' @description The features that are logarithms of whole numbers: they are
#'   compared with the training range as whole numbers (see
#'   \code{\link{DAISIE_A_nn_outside_range}()}).
#'
#' @inheritParams DAISIE_A_nn_feature_names
#' @return A list with \code{log} (features \eqn{\ln x}) and \code{log1p}
#'   (features \eqn{\ln(1 + x)}).
#' @keywords internal
DAISIE_A_nn_count_features <- function(n_islands, sampling = TRUE) {
  nm <- DAISIE_A_nn_feature_names(n_islands, sampling)
  log1p_f <- c("log_present", "log_species", "log_clades", "log_clades_multi",
               "log_I", "log_E", grep("^isl[0-9]+_log_", nm, value = TRUE),
               grep("^pair_", nm, value = TRUE), "log_nodes",
               paste0("ltt", 1:20),
               if (sampling) c("log_missing", "log_I_unknown"))
  list(log = c("logM", "size_max", "log_maxcount",
               if (sampling) "log_maxcount_all"),
       log1p = log1p_f)
}

#' Summary statistics of an archipelago dataset (input of DAISIE_A_NN)
#'
#' @description Computes the summary statistics that
#'   \code{\link{DAISIE_A_NN}()} gives to its neural network. The times are
#'   divided by the age of the archipelago. See the comments at the top of
#'   the source file for the list.
#'
#' @param datalist Archipelago datalist, as made by
#'   \code{\link{DAISIE_A_sim_to_datalist}()}: the first element has
#'   \code{island_age}, \code{not_present} and \code{n_islands}, the others
#'   (one per mainland species with species on the archipelago) have
#'   \code{clades} (each with \code{colonisation_time} and the node table
#'   \code{nodes} with columns \code{node}, \code{parent}, \code{age},
#'   \code{range} and \code{type}) and \code{missing} (the ranges of the
#'   endemic species of this mainland species that are not in the
#'   phylogenies; the islands must be known). A clade that consists of one
#'   non-endemic species may have \code{colonisation_time = NA} (unknown; see
#'   \code{\link{DAISIE_A_singleton_clade}()}).
#'
#' @return A named numeric vector without missing values, with the names of
#'   \code{DAISIE_A_nn_feature_names(n_islands)}.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' layout <- DAISIE_A_nn_layout(n_islands = 2, k = 2, M = 100)
#' set.seed(1)
#' s <- DAISIE_A_nn_simulate(c(lac = 2, mu = 0.5, K = 20, gam = 0.05,
#'                             alpha = 1, disp = 0.5), layout)
#' DAISIE_A_nn_features(s$datalist)
DAISIE_A_nn_features <- function(datalist) {
  info <- datalist[[1]]
  island_age <- info$island_age
  n <- info$n_islands
  if (is.null(island_age) || is.null(n) || is.null(info$not_present)) {
    stop("datalist[[1]] must have island_age, not_present and n_islands.")
  }
  entries <- datalist[-1]
  n_present <- length(entries)
  M <- info$not_present + n_present
  # all clades in one table of nodes
  clade_entry <- integer(0)
  col_time <- numeric(0)
  node_tabs <- list()
  missing_range <- character(0)
  missing_entry <- integer(0)
  for (e in seq_along(entries)) {
    x <- entries[[e]]
    if (length(x$missing) > 0) {
      if (any(is.na(x$missing))) {
        stop("The islands of the missing species must be known.")
      }
      missing_range <- c(missing_range, x$missing)
      missing_entry <- c(missing_entry, rep(e, length(x$missing)))
    }
    if (!is.null(x$nonendemic_range) && !all(is.na(x$nonendemic_range))) {
      stop("'nonendemic_range' is not supported by DAISIE_A_NN(): give the ",
           "non-endemic species as tips of type \"I\" in the clades.")
    }
    for (cl in x$clades) {
      clade_entry <- c(clade_entry, e)
      col_time <- c(col_time, cl$colonisation_time)
      node_tabs[[length(node_tabs) + 1]] <- cl$nodes
    }
  }
  n_clades <- length(node_tabs)
  if (n_clades == 0) stop("The archipelago has no species.")
  col_time <- col_time / island_age
  n_nodes <- vapply(node_tabs, nrow, 1L)
  offset <- c(0L, cumsum(n_nodes))[seq_len(n_clades)]
  clade <- rep(seq_len(n_clades), n_nodes)
  par_local <- unlist(lapply(node_tabs, function(d) d$parent))
  parent <- ifelse(par_local > 0, par_local + rep(offset, n_nodes), 0L)
  node_id <- unlist(lapply(node_tabs, function(d) d$node)) +
    rep(offset, n_nodes)
  if (!identical(as.numeric(node_id), as.numeric(seq_along(node_id))) ||
      !identical(as.numeric(which(parent == 0)), as.numeric(offset + 1))) {
    stop("The nodes of every clade must be numbered 1, 2, ... in their rows, ",
         "with the root (parent 0) in the first row.")
  }
  age <- unlist(lapply(node_tabs, function(d) d$age)) / island_age
  range <- unlist(lapply(node_tabs, function(d) d$range))
  type <- unlist(lapply(node_tabs, function(d) d$type))
  n_children <- tabulate(parent[parent > 0], length(parent))
  is_tip <- n_children == 0
  if (any(is.na(range[is_tip])) || any(nchar(range[is_tip]) != n)) {
    stop("Every tip needs a range of ", n, " characters (0/1).")
  }
  if (!all(type[is_tip] %in% c("I", "E"))) {
    stop("The type of every tip must be \"I\" or \"E\".")
  }
  if (any(parent >= seq_along(parent))) {
    stop("In every clade the parents must come before their children.")
  }
  tips <- which(is_tip)
  occ_tip <- matrix(as.integer(unlist(strsplit(range[tips], ""))),
                    ncol = n, byrow = TRUE)
  if (any(is.na(occ_tip)) || any(occ_tip > 1) || any(rowSums(occ_tip) == 0)) {
    stop("The ranges must be strings of 0 and 1 with at least one 1.")
  }
  S <- length(tips)
  tip_clade <- clade[tips]
  is_I <- type[tips] == "I"
  size <- tabulate(tip_clade, n_clades)
  multi <- size > 1
  rsize <- rowSums(occ_tip)
  col_known <- !is.na(col_time)
  single_I <- size == 1 & is_I[match(seq_len(n_clades), tip_clade)]
  if (any(!col_known & !single_I)) {
    stop("Only a clade that consists of one non-endemic species can have an ",
         "unknown colonization time (NA).")
  }
  occ_missing <- matrix(as.integer(unlist(strsplit(missing_range, ""))),
                        ncol = n, byrow = TRUE)
  if (length(missing_range) &&
      (any(nchar(missing_range) != n) || any(is.na(occ_missing)) ||
       any(occ_missing > 1) || any(rowSums(occ_missing) == 0))) {
    stop("The ranges of the missing species must be strings of ", n,
         " characters 0 and 1 with at least one 1.")
  }

  q <- function(x, p) {
    if (length(x)) {
      as.numeric(stats::quantile(x, p, names = FALSE, type = 7))
    } else {
      rep(0, length(p))
    }
  }
  mn <- function(x) if (length(x)) mean(x) else 0
  sdv <- function(x) if (length(x) > 1) stats::sd(x) else 0
  frac <- function(a, b) if (b > 0) a / b else 0

  # size and pool
  f_size <- c(log(M), log1p(n_present), n_present / M, log1p(S),
              log1p(n_clades), log1p(sum(multi)))
  # types
  clades_per_entry <- tabulate(clade_entry, max(1L, n_present))
  mixed <- tapply(is_I, tip_clade, function(v) any(v) && any(!v))
  f_type <- c(mean(is_I), mean(!is_I & !multi[tip_clade]),
              mean(!is_I & multi[tip_clade]), mean(mixed),
              log1p(sum(is_I)), log1p(sum(!is_I)),
              mean(clades_per_entry > 1))
  # ranges
  f_range <- c(tabulate(rsize, n) / S, mn(rsize[!is_I]) / n,
               mn(rsize[is_I]) / n)
  # islands
  sie <- !is_I & rsize == 1
  f_isl <- as.vector(rbind(
    log1p(colSums(occ_tip)),
    log1p(colSums(occ_tip[is_I, , drop = FALSE])),
    log1p(colSums(occ_tip[sie, , drop = FALSE])),
    log1p(colSums(rowsum(occ_tip, tip_clade) > 0))
  ))
  # pairs of islands
  f_pair <- if (n > 1) {
    both <- crossprod(occ_tip)
    cmb <- utils::combn(n, 2)
    log1p(both[cbind(cmb[1, ], cmb[2, ])])
  } else {
    numeric(0)
  }
  # clade sizes
  f_csize <- c(q(log(size), c(0.5, 0.75, 0.9)), log(max(size)),
               mean(size == 1), log(mean(size)))
  # colonization times
  f_col <- c(q(col_time[col_known], c(0.1, 0.25, 0.5, 0.75, 0.9)),
             mn(col_time[col_known]))
  # crown ages (the crown is the first row of a clade with 2 or more species)
  crown <- offset[multi] + 1L
  crown_age <- age[crown]
  f_crown <- c(q(crown_age, 0.5), if (length(crown_age)) max(crown_age) else 0,
               mn(crown_age / col_time[multi]))
  # branching times
  internal <- which(!is_tip)
  bt <- age[internal]
  f_bt <- c(q(bt, c(0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9,
                    0.95)), log1p(length(internal)))
  # lineages through time, with the stems: every clade starts one lineage at
  # its colonization time and a node with m daughters adds m - 1
  ev_age <- c(col_time[col_known], bt)
  ev_add <- c(rep(1, sum(col_known)), n_children[internal] - 1)
  grid <- seq(0.975, 0.025, length.out = 20)
  cum <- cumsum(ev_add[order(-ev_age)])
  # k: number of events at ages >= the grid point
  k <- vapply(grid, function(t) sum(ev_age >= t), 0)
  f_ltt <- log1p(ifelse(k == 0, 0, cum[pmax(k, 1)]))
  # branch lengths
  has_parent <- parent > 0
  len <- rep(NA_real_, length(age))
  len[has_parent] <- age[parent[has_parent]] - age[has_parent]
  term <- len[is_tip & has_parent]
  inter <- len[!is_tip & has_parent]
  stem <- col_time[multi] - crown_age
  f_br <- c(q(term, c(0.1, 0.25, 0.5, 0.75, 0.9)), mn(term), sdv(term),
            q(inter, c(0.1, 0.25, 0.5, 0.75, 0.9)), mn(inter), sdv(inter),
            q(stem, 0.5), mn(stem))
  # ranges in the phylogenies: the islands below every node, as integer
  # codes (bit i - 1 for island i)
  code <- integer(length(age))
  code[tips] <- as.integer(occ_tip %*% 2^(seq_len(n) - 1))
  for (u in rev(which(has_parent))) {
    code[parent[u]] <- bitwOr(code[parent[u]], code[u])
  }
  popcount <- function(x) {
    if (!length(x)) return(numeric(0))
    rowSums(outer(x, 2^(seq_len(n) - 1), function(a, b) (a %/% b) %% 2))
  }
  # pairs of daughters of every node (one pair for a bifurcation)
  child <- which(has_parent)
  child <- child[order(parent[child], child)]
  pa <- parent[child]
  first <- which(!duplicated(pa))
  m_kids <- n_children[pa[first]]
  pair_a <- child[first[m_kids == 2]]
  pair_b <- child[first[m_kids == 2] + 1L]
  for (w in which(m_kids > 2)) {
    ch <- child[first[w] + seq_len(m_kids[w]) - 1L]
    cmb <- utils::combn(length(ch), 2)
    pair_a <- c(pair_a, ch[cmb[1, ]])
    pair_b <- c(pair_b, ch[cmb[2, ]])
  }
  n_and <- popcount(bitwAnd(code[pair_a], code[pair_b]))
  n_a <- popcount(code[pair_a])
  n_b <- popcount(code[pair_b])
  n_or <- popcount(bitwOr(code[pair_a], code[pair_b]))
  n_pairs <- length(pair_a)
  n_disj <- sum(n_and == 0)
  n_nest <- sum(n_and > 0 & (n_and == n_a | n_and == n_b))
  jac <- n_and / n_or
  # cherries: bifurcations with two tips
  cherry <- m_kids == 2
  ca <- child[first[cherry]]
  cb <- child[first[cherry] + 1L]
  both_tips <- is_tip[ca] & is_tip[cb]
  ca <- ca[both_tips]
  cb <- cb[both_tips]
  n_cherry <- length(ca)
  tip_pos <- match(seq_along(age), tips)
  c_same <- sum(code[ca] == code[cb] & popcount(code[ca]) == 1)
  c_disj <- sum(bitwAnd(code[ca], code[cb]) == 0)
  c_ie <- sum(is_I[tip_pos[ca]] != is_I[tip_pos[cb]])
  f_rp <- c(frac(n_disj, n_pairs), frac(n_nest, n_pairs), mn(jac),
            frac(c_same, n_cherry), frac(c_disj, n_cherry),
            frac(c_ie, n_cherry))
  # flags
  f_flag <- as.numeric(c(any(multi), any(is_I), any(!is_I), any(rsize > 1)))
  # carrying capacity: the largest number of species of one mainland species
  # on one island
  f_K <- log(max(rowsum(occ_tip, clade_entry[tip_clade])))
  # incomplete sampling
  n_missing <- length(missing_range)
  unknown <- single_I & !col_known
  f_samp <- c(log1p(n_missing), log((S + n_missing) / S),
              frac(length(unique(missing_entry)), n_present),
              log1p(colSums(occ_missing)), log1p(sum(unknown)),
              frac(sum(unknown), sum(single_I)),
              log(max(rowsum(rbind(occ_tip, occ_missing),
                             c(clade_entry[tip_clade], missing_entry)))))
  out <- c(f_size, f_type, f_range, f_isl, f_pair, f_csize, f_col, f_crown,
           f_bt, f_ltt, f_br, f_rp, f_flag, f_K, f_samp)
  names(out) <- DAISIE_A_nn_feature_names(n)
  if (any(!is.finite(out))) stop("Non-finite summary statistic.")
  out
}

#' Largest number of species of one mainland species on one island
#'
#' @description Under diversity dependence with carrying capacity \eqn{K}
#'   (per mainland species and island), an island never has more than
#'   \eqn{\lceil K \rceil} species of one mainland species, so \eqn{K >} this
#'   number minus 1. The missing species count too. \code{\link{DAISIE_A_NN}()}
#'   uses this as the lower edge of \code{K}.
#'
#' @inheritParams DAISIE_A_nn_features
#' @return A whole number.
#' @keywords internal
DAISIE_A_nn_max_count <- function(datalist) {
  round(exp(DAISIE_A_nn_features(datalist)[["log_maxcount_all"]]))
}
