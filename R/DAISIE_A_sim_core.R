# Core of the archipelago simulation (DAISIE_A, version 10: divergence states).
#
# DAISIE_A_sim_core_R() is the reference implementation in R;
# src/DAISIE_A_sim.cpp implements the same algorithm in C++ with the same
# sequence of random numbers, so that both give identical output for the same
# seed (DAISIE_A_sim(..., use_cpp = TRUE / FALSE)). Any change here must be
# made there too.
#
# A lineage is a list with
#   id, anc, colt, type (1 = I non-endemic, 2 = A anagenetic, 3 = C
#   cladogenetic), ana (0, 1 = "Immig_parent", 2 = "Clado_extinct"), node
#   (genealogy node at the start of its current branch), side (1 = A, 2 = B),
#   clade (colonization event);
#   occ   0/1 vector of length n: the range;
#   S     (n + 1) x (n + 1) matrix of divergence states of the tracked pairs
#         (node n + 1 is the mainland), -1 = not tracked;
#   Tau   matching matrix with the time of the first step 0 -> 1 after the
#         last reset (-Inf while the state is 0);
#   s     within-island states (protracted option), stau their 0 -> 1 times.
# Tracked pairs: all pairs of adjacent nodes in the range (mainland and island
# i are adjacent if gam_i > 0, and only for non-endemics), plus gap pairs
# between parts of a range that are not connected by adjacent pairs.
#
# The genealogy (st$gen) has columns node, parent, time (as reported: the
# split, or with protracted = TRUE the start of divergence), kind
# (1 colonization, 2 speciation, 3 extinction, 4 replaced by recolonization,
# 5 extant tip), side, clade, species and time_split (time of the event).

.DA_ID <- 1L
.DA_ANC <- 2L
.DA_COLT <- 3L
.DA_TYPE <- 4L
.DA_ANA <- 5L
.DA_NODE <- 6L
.DA_SIDE <- 7L
.DA_CLADE <- 8L
.DA_NFIX <- 8L
.DA_GEN_COLS <- c("node", "parent", "time", "kind", "side", "clade",
                  "species", "time_split")

#' Settings of the DAISIE_A simulation core
#'
#' @param pars A \code{DAISIE_A_pars} object.
#' @param total_time Simulation time.
#' @param protracted Logical, see \code{\link{DAISIE_A_sim}()}.
#' @param sampler \code{"list"} or \code{"tree"}, see
#'   \code{\link{DAISIE_A_sim}()}.
#' @return List of settings used by both implementations of the core. The C++
#'   implementation also needs the element \code{mainland_n} and accepts an
#'   optional element \code{ages} (sampling ages, see
#'   \code{\link{DAISIE_A_call_cpp}()}).
#' @keywords internal
DAISIE_A_core_cfg <- function(pars, total_time, protracted,
                              sampler = "list") {
  sampler <- match.arg(sampler, c("list", "tree"))
  n <- pars$n_islands
  n1 <- n + 1L
  A1 <- matrix(FALSE, n1, n1)
  A1[seq_len(n), seq_len(n)] <- pars$adjacency
  A1[n1, seq_len(n)] <- pars$gam > 0
  A1[seq_len(n), n1] <- pars$gam > 0
  diag(A1) <- FALSE
  list(n = n, lac = pars$lac, mu = pars$mu, K = pars$K, gam = pars$gam,
       beta = pars$beta, alpha = pars$alpha, k = pars$k, D = pars$D, A1 = A1,
       split_single = pars$clado_single == "split",
       protracted = isTRUE(protracted),
       emerge = DAISIE_A_emergence_times(pars, total_time),
       submerge = DAISIE_A_submergence_times(pars, total_time),
       total_time = total_time, sampler = sampler)
}

#' Internal function of the DAISIE_A simulation: one clade (or island-wide)
#'
#' @description Simulates the archipelago model for \code{mainland_n}
#'   mainland species with a Gillespie algorithm and converts the result into
#'   the output of \code{\link{DAISIE_A_sim}()}. With \code{mainland_n = 1}
#'   this simulates one clade under clade-specific diversity dependence.
#'
#' @param time Simulation time (age of the oldest island).
#' @param mainland_n Number of mainland species.
#' @param pars A \code{DAISIE_A_pars} object, see
#'   \code{\link{DAISIE_A_create_pars}()}.
#' @param protracted Logical, see \code{\link{DAISIE_A_sim}()}.
#' @param use_cpp Logical; use the C++ implementation (default) or the R
#'   reference implementation. Both give the same result for the same seed.
#' @param sampler \code{"list"} (default) or \code{"tree"}, see
#'   \code{\link{DAISIE_A_sim}()}.
#'
#' @return A list as returned by \code{\link{DAISIE_create_island}()}
#'   (\code{stt_table}, \code{branching_times}, \code{stac},
#'   \code{missing_species}, and \code{all_colonisations} if relevant), where
#'   the archipelago is treated as a single island, with the additional
#'   archipelago elements \code{stt_islands}, \code{species} and
#'   \code{clades}, see \code{\link{DAISIE_A_sim}()}.
#' @keywords internal
DAISIE_A_sim_core <- function(time,
                              mainland_n = 1,
                              pars,
                              protracted = FALSE,
                              use_cpp = TRUE,
                              sampler = "list") {
  testit::assert(DAISIE_A_are_pars(pars))
  if (all(pars$gam == 0)) {
    stop("Archipelago has no species and the rate of
    colonization is zero. Archipelago cannot be colonized.")
  }
  core <- if (use_cpp) {
    DAISIE_A_sim_core_cpp(time = time, mainland_n = mainland_n, pars = pars,
                          protracted = protracted, sampler = sampler)
  } else {
    DAISIE_A_sim_core_R(time = time, mainland_n = mainland_n, pars = pars,
                        protracted = protracted, sampler = sampler)
  }
  DAISIE_A_create_island(core = core, total_time = time,
                         mainland_n = mainland_n, pars = pars,
                         protracted = protracted)
}

#' C++ implementation of the DAISIE_A simulation core
#'
#' @inheritParams DAISIE_A_sim_core
#' @inheritParams DAISIE_A_sim_core_R
#' @return See \code{\link{DAISIE_A_sim_core_R}()}.
#' @keywords internal
DAISIE_A_sim_core_cpp <- function(time, mainland_n, pars, protracted,
                                  sampler = "list", max_lineages = Inf,
                                  max_events = Inf) {
  cfg <- DAISIE_A_core_cfg(pars, time, protracted, sampler)
  cfg$mainland_n <- as.integer(mainland_n)
  cfg$max_lineages <- max_lineages
  cfg$max_events <- max_events
  DAISIE_A_call_cpp(cfg)
}

#' Run the C++ implementation of the DAISIE_A simulation core
#'
#' @param cfg Settings, see \code{\link{DAISIE_A_core_cfg}()}, with the
#'   element \code{mainland_n} (integer) and optionally \code{ages}: the
#'   sampling ages (decreasing, before present, as returned by
#'   \code{\link{DAISIE_A_sample_ages}()}). With \code{ages}, the
#'   species-through-time tables have one row per sampling age, with the
#'   values that sampling the full tables with \code{findInterval()} gives;
#'   without, a row whenever the counts change, as in
#'   \code{\link{DAISIE_A_sim_core_R}()}.
#' @return See \code{\link{DAISIE_A_sim_core_R}()}.
#' @keywords internal
DAISIE_A_call_cpp <- function(cfg) {
  out <- .Call("DAISIE_A_sim_cpp", cfg, PACKAGE = "DAISIE")
  colnames(out$gen) <- .DA_GEN_COLS
  colnames(out$stt_table) <- c("Time", "nI", "nA", "nC")
  colnames(out$stt_islands) <- DAISIE_A_stt_island_names(cfg$n)
  out
}

#' Sampling ages of the species-through-time tables
#'
#' @param total_time Simulation time.
#' @param sample_freq Number of sampling intervals (finite).
#' @return The \code{sample_freq + 1} ages from \code{total_time} to 0, as in
#'   \code{\link{DAISIE_format_CS}()}.
#' @keywords internal
DAISIE_A_sample_ages <- function(total_time, sample_freq) {
  rev(seq(from = 0, to = total_time, length.out = sample_freq + 1))
}

#' R reference implementation of the DAISIE_A simulation core
#'
#' @inheritParams DAISIE_A_sim_core
#' @param max_lineages The simulation stops as soon as more lineages than this
#'   are alive (default \code{Inf}); the result then has \code{stopped =
#'   TRUE}. Used for the training data of \code{\link{DAISIE_A_NN}()}.
#' @param max_events The simulation stops as soon as more events than this
#'   have happened (default \code{Inf}), also with \code{stopped = TRUE}.
#' @return A list with \code{spec} (one row per extant lineage: ID, mainland
#'   ancestor, colonization time, type, anagenetic origin, genealogy node,
#'   side, clade, and the range as 0/1 columns), \code{gen} (genealogy),
#'   \code{stt_table}, \code{stt_islands}, \code{n_events} and
#'   \code{stopped} (\code{TRUE} if the simulation was stopped by
#'   \code{max_lineages} or \code{max_events}).
#' @keywords internal
DAISIE_A_sim_core_R <- function(time, mainland_n, pars, protracted,
                                sampler = "list", max_lineages = Inf,
                                max_events = Inf) {
  total_time <- time
  cfg <- DAISIE_A_core_cfg(pars, total_time, protracted, sampler)
  tree <- cfg$sampler == "tree"
  n <- cfg$n
  st <- list(lin = list(),
             gen = matrix(NA_real_, nrow = 64, ncol = 8,
                          dimnames = list(NULL, .DA_GEN_COLS)),
             n_gen = 0L, n_clades = 0L, maxspecID = mainland_n,
             mainland_n = mainland_n,
             slot = integer(0), free_slots = integer(0), next_slot = 0L)
  stt <- DAISIE_A_init_stt(total_time = total_time, n_islands = n)
  timeval <- 0
  n_events <- 0
  debug <- isTRUE(getOption("DAISIE_A.debug", FALSE))
  stopped <- FALSE
  while (timeval < total_time) {
    if (length(st$lin) > max_lineages || n_events > max_events) {
      stopped <- TRUE
      break
    }
    ev <- if (tree) DA_events_tree(st, cfg, timeval) else
      DA_events(st, cfg, timeval)
    total <- if (length(ev$cs) > 0) ev$cs[length(ev$cs)] else 0
    if (total > 0) {
      new_time <- timeval + stats::rexp(1, total)
    } else {
      new_time <- total_time
    }
    later <- c(cfg$emerge[cfg$emerge > timeval],
               cfg$submerge[cfg$submerge > timeval])
    next_island_event <- if (length(later) > 0) min(later) else Inf
    if (next_island_event < total_time && new_time >= next_island_event) {
      # An island emerges or submerges before the next event: the rates
      # change. Because the process is memoryless, we move to that time and
      # draw a new waiting time.
      timeval <- next_island_event
      sinking <- which(cfg$submerge == timeval)
      for (i in sinking) st <- DA_submerge(st, i, timeval, cfg)
      if (debug) DA_check_invariants(st, cfg)
      if (length(sinking) > 0) {
        stt <- DA_stt_row(stt, st, total_time - timeval, cfg)
      }
      next
    }
    timeval <- new_time
    if (timeval < total_time) {
      target <- stats::runif(1) * total
      if (tree) {
        ev <- DA_select_tree(st, ev, target)
        e <- 1L
      } else {
        e <- 1L
        while (ev$cs[e] <= target) e <- e + 1L
      }
      st <- DA_apply(st, ev, e, timeval, cfg)
      if (debug) DA_check_invariants(st, cfg)
      n_events <- n_events + 1
      stt <- DA_stt_row(stt, st, total_time - timeval, cfg)
    }
  }
  stt_table <- stt$table[seq_len(stt$n), , drop = FALSE]
  stt_islands <- stt$islands[seq_len(stt$n), , drop = FALSE]
  stt_table <- rbind(stt_table, c(0, stt_table[nrow(stt_table), 2:4]))
  stt_islands <- rbind(stt_islands, c(0, stt_islands[nrow(stt_islands), -1]))
  L <- length(st$lin)
  spec <- matrix(NA_real_, nrow = L, ncol = .DA_NFIX + n)
  for (r in seq_len(L)) {
    x <- st$lin[[r]]
    spec[r, ] <- c(x$id, x$anc, x$colt, x$type, x$ana, x$node, x$side,
                   x$clade, x$occ)
  }
  list(spec = spec, gen = st$gen[seq_len(st$n_gen), , drop = FALSE],
       stt_table = stt_table, stt_islands = stt_islands,
       n_events = n_events, stopped = stopped)
}

#' Events of the DAISIE_A simulation and their rates
#'
#' @description Lists all events with a positive rate, in a fixed order that
#'   the C++ implementation follows too: colonizations (per mainland species
#'   and island), then per lineage its local extinctions, within-island
#'   speciation (or within-island steps of the protracted option), dispersal
#'   events and divergence steps. Events that would change nothing (gene flow
#'   between populations whose pair is at 0) are left out.
#'
#' @param st State list.
#' @param cfg Settings, see \code{\link{DAISIE_A_core_cfg}()}.
#' @param timeval Current (forward) time.
#' @return List with the number of events \code{n}, their cumulative rates
#'   \code{cs} and the event descriptors \code{type} (1 colonization, 2
#'   extinction, 3 within-island, 4 dispersal, 5 divergence step), \code{r}
#'   (lineage, or mainland species for colonization), \code{a}, \code{b}.
#' @keywords internal
DA_events <- function(st, cfg, timeval) {
  n <- cfg$n
  exists <- cfg$emerge <= timeval & cfg$submerge > timeval
  ni <- numeric(n)
  for (L in st$lin) ni <- ni + L$occ
  f <- pmax(0, 1 - ni / cfg$K)
  col <- DA_colonization_events(st, cfg, f, exists)
  rate <- list(col$rate)
  type <- list(rep(1L, length(col$rate)))
  er <- list(col$r)
  ea <- list(col$a)
  eb <- list(integer(length(col$rate)))
  for (r in seq_along(st$lin)) {
    e <- DA_lineage_entries(st$lin[[r]], cfg, exists)
    x <- e$base
    dd <- e$dd > 0
    x[dd] <- e$base[dd] * f[e$dd[dd]]
    keep <- x > 0
    rate[[r + 1L]] <- x[keep]
    type[[r + 1L]] <- e$type[keep]
    er[[r + 1L]] <- rep(r, sum(keep))
    ea[[r + 1L]] <- e$a[keep]
    eb[[r + 1L]] <- e$b[keep]
  }
  rate <- unlist(rate)
  m_ev <- length(rate)
  cs <- numeric(m_ev)
  acc <- 0
  for (e in seq_len(m_ev)) {
    acc <- acc + rate[e]
    cs[e] <- acc
  }
  list(n = m_ev, cs = cs, type = unlist(type), r = unlist(er),
       a = unlist(ea), b = unlist(eb))
}

#' Colonization events of the DAISIE_A simulation
#'
#' @param st State list.
#' @param cfg Settings, see \code{\link{DAISIE_A_core_cfg}()}.
#' @param f Diversity-dependence factors of the islands.
#' @param exists Logical vector: which islands exist.
#' @return List with the rates \code{rate}, mainland species \code{r} and
#'   islands \code{a} of the colonizations with a positive rate (per mainland
#'   species, per island).
#' @keywords internal
DA_colonization_events <- function(st, cfg, f, exists) {
  n <- cfg$n
  n1 <- n + 1L
  ne_row <- integer(st$mainland_n)
  for (r in seq_along(st$lin)) {
    if (st$lin[[r]]$type == 1) ne_row[st$lin[[r]]$id] <- r
  }
  rate <- numeric(0)
  er <- integer(0)
  ea <- integer(0)
  for (m in seq_len(st$mainland_n)) {
    for (i in seq_len(n)) {
      if (!exists[i] || cfg$gam[i] == 0) next
      r <- ne_row[m]
      if (r == 0L) {
        x <- cfg$gam[i] * f[i]
      } else {
        L <- st$lin[[r]]
        if (L$occ[i] == 0L) {
          x <- cfg$gam[i] * f[i]
        } else if (sum(L$occ) == 1L) {
          x <- cfg$gam[i]
        } else if (L$S[i, n1] > 0 || (cfg$protracted && L$s[i] > 0L)) {
          x <- cfg$gam[i]
        } else {
          x <- 0
        }
      }
      if (x > 0) {
        rate <- c(rate, x)
        er <- c(er, m)
        ea <- c(ea, i)
      }
    }
  }
  list(rate = rate, r = er, a = ea)
}

#' Possible events of one lineage of the DAISIE_A simulation
#'
#' @description The events of one lineage other than colonization, in the
#'   order of \code{\link{DA_events}()}: local extinctions, within-island
#'   speciation (or within-island steps), dispersal and divergence steps.
#'
#' @param L Lineage.
#' @param cfg Settings.
#' @param exists Logical vector: which islands exist.
#' @return List with, per event, the rate \code{base} without the
#'   diversity-dependence factor, the island \code{dd} whose factor
#'   multiplies it (0: none), and \code{type}, \code{a} and \code{b} (0 if
#'   not used) as in \code{\link{DA_events}()}.
#' @keywords internal
DA_lineage_entries <- function(L, cfg, exists) {
  n <- cfg$n
  k <- cfg$k
  base <- numeric(0)
  dd <- integer(0)
  type <- integer(0)
  ea <- integer(0)
  eb <- integer(0)
  add <- function(x, d, ty, a, b = 0L) {
    base <<- c(base, x)
    dd <<- c(dd, d)
    type <<- c(type, ty)
    ea <<- c(ea, a)
    eb <<- c(eb, b)
  }
  R <- which(L$occ == 1L)
  for (i in R) {
    if (cfg$mu[i] > 0) add(cfg$mu[i], 0L, 2L, i)
  }
  for (i in R) {
    if (cfg$protracted) {
      if (cfg$beta[i] > 0) {
        add(cfg$beta[i], if (L$s[i] == k - 1L) i else 0L, 3L, i)
      }
    } else if (cfg$lac[i] > 0) {
      add(cfg$lac[i], i, 3L, i)
    }
  }
  for (i in R) {
    for (j in seq_len(n)) {
      if (j == i || cfg$D[i, j] == 0 || !exists[j]) next
      if (L$occ[j] == 0L) {
        add(cfg$D[i, j], j, 4L, i, j)
      } else if (L$S[i, j] > 0 || (cfg$protracted && L$s[j] > 0L)) {
        add(cfg$D[i, j], 0L, 4L, i, j)
      }
    }
  }
  if (cfg$alpha > 0) {
    nodes <- DA_nodes(L, n)
    for (a in nodes) {
      for (b in nodes) {
        if (a < b && L$S[a, b] >= 0 && L$S[a, b] < k) {
          add(cfg$alpha, 0L, 5L, a, b)
        }
      }
    }
  }
  list(base = base, dd = dd, type = type, a = ea, b = eb)
}

#' Events of the DAISIE_A simulation for the tree sampler
#'
#' @description The colonizations as in \code{\link{DA_events}()}, and the
#'   events of the lineages summed in sum trees: one tree for the events
#'   without a diversity-dependence factor and one per island for the events
#'   multiplied by that island's factor. The leaves are the slots of the
#'   lineages (\code{st$slot}); each internal node is the sum of its two
#'   children. The C++ implementation updates the same trees when lineages
#'   change; because every node is the sum of its children, the values are
#'   the same.
#'
#' @inheritParams DA_events
#' @return List with the cumulative rates \code{cs} (the colonizations, then
#'   the components: no factor, island 1, ..., island n), the number of
#'   colonizations \code{nc}, the colonizations \code{col}, the trees
#'   \code{trees} (component 0 first), their number of leaves \code{cap},
#'   the events of the lineages \code{ent} (see
#'   \code{\link{DA_lineage_entries}()}) and the factors \code{f}.
#' @keywords internal
DA_events_tree <- function(st, cfg, timeval) {
  n <- cfg$n
  exists <- cfg$emerge <= timeval & cfg$submerge > timeval
  ni <- numeric(n)
  for (L in st$lin) ni <- ni + L$occ
  f <- pmax(0, 1 - ni / cfg$K)
  col <- DA_colonization_events(st, cfg, f, exists)
  ent <- lapply(st$lin, DA_lineage_entries, cfg = cfg, exists = exists)
  n_slots <- if (length(st$slot) > 0) max(st$slot) + 1L else 1L
  cap <- 1L
  while (cap < n_slots) cap <- 2L * cap
  trees <- vector("list", n + 1L)
  for (comp in 0:n) {
    leaves <- numeric(cap)
    for (r in seq_along(st$lin)) {
      e <- ent[[r]]
      acc <- 0
      for (q in which(e$dd == comp)) acc <- acc + e$base[q]
      leaves[st$slot[r] + 1L] <- acc
    }
    trees[[comp + 1L]] <- DA_sum_tree(leaves)
  }
  nc <- length(col$rate)
  cs <- numeric(nc + n + 1L)
  acc <- 0
  for (e in seq_len(nc)) {
    acc <- acc + col$rate[e]
    cs[e] <- acc
  }
  acc <- acc + trees[[1]][1]
  cs[nc + 1L] <- acc
  for (j in seq_len(n)) {
    x <- f[j] * trees[[j + 1L]][1]
    acc <- acc + x
    cs[nc + 1L + j] <- acc
  }
  list(cs = cs, nc = nc, col = col, trees = trees, cap = cap, ent = ent,
       f = f)
}

#' Sum tree over leaves
#'
#' @param leaves Numeric vector; its length is a power of 2.
#' @return Vector of length \code{2 * length(leaves) - 1}: node \code{q} has
#'   children \code{2 q} and \code{2 q + 1}, the leaves are at
#'   \code{length(leaves) + 0, 1, ...}, and node 1 is the root (the total).
#' @keywords internal
DA_sum_tree <- function(leaves) {
  cap <- length(leaves)
  tree <- c(numeric(cap - 1L), leaves)
  lo <- cap %/% 2L
  while (lo >= 1L) {
    idx <- lo:(2L * lo - 1L)
    tree[idx] <- tree[2L * idx] + tree[2L * idx + 1L]
    lo <- lo %/% 2L
  }
  tree
}

#' Select the event of the tree sampler
#'
#' @param st State list.
#' @param ev Output of \code{\link{DA_events_tree}()}.
#' @param target Uniform random number times the total rate.
#' @return The event, as a list with \code{type}, \code{r}, \code{a} and
#'   \code{b} (one element each, see \code{\link{DA_events}()}).
#' @keywords internal
DA_select_tree <- function(st, ev, target) {
  e <- 1L
  while (ev$cs[e] <= target) e <- e + 1L
  if (e <= ev$nc) {
    return(list(type = 1L, r = ev$col$r[e], a = ev$col$a[e], b = 0L))
  }
  comp <- e - ev$nc - 1L
  v <- target - (if (e > 1L) ev$cs[e - 1L] else 0)
  if (comp > 0L) v <- v / ev$f[comp]
  tree <- ev$trees[[comp + 1L]]
  node <- 1L
  while (node < ev$cap) {
    left <- tree[2L * node]
    right <- tree[2L * node + 1L]
    if (v < left || right == 0) {
      node <- 2L * node
    } else {
      v <- v - left
      node <- 2L * node + 1L
    }
  }
  r <- which(st$slot == node - ev$cap)
  ent <- ev$ent[[r]]
  acc <- 0
  chosen <- 0L
  for (q in which(ent$dd == comp)) {
    chosen <- q
    acc <- acc + ent$base[q]
    if (v < acc) break
  }
  list(type = ent$type[chosen], r = r, a = ent$a[chosen], b = ent$b[chosen])
}

#' Add a lineage to the state of the DAISIE_A simulation
#'
#' @param st State list.
#' @param L Lineage.
#' @return Updated state list; the lineage takes the lowest free slot.
#' @keywords internal
DA_push <- function(st, L) {
  st$lin[[length(st$lin) + 1L]] <- L
  if (length(st$free_slots) > 0) {
    s <- st$free_slots[1]
    st$free_slots <- st$free_slots[-1]
  } else {
    s <- st$next_slot
    st$next_slot <- st$next_slot + 1L
  }
  st$slot <- c(st$slot, s)
  st
}

#' Remove a lineage from the state of the DAISIE_A simulation
#'
#' @param st State list.
#' @param r Lineage.
#' @return Updated state list; the slot of the lineage becomes free.
#' @keywords internal
DA_erase <- function(st, r) {
  st$free_slots <- sort(c(st$free_slots, st$slot[r]))
  st$slot <- st$slot[-r]
  st$lin[[r]] <- NULL
  st
}

#' Make a sampled event of the DAISIE_A simulation happen
#'
#' @param st State list.
#' @param ev Events, see \code{\link{DA_events}()}.
#' @param e Index of the event.
#' @param t Current (forward) time.
#' @param cfg Settings.
#' @return Updated state list.
#' @keywords internal
DA_apply <- function(st, ev, e, t, cfg) {
  n <- cfg$n
  n1 <- n + 1L
  r <- ev$r[e]
  a <- ev$a[e]
  b <- ev$b[e]
  type <- ev$type[e]
  if (type == 1L) {
    # colonization of island a by mainland species r
    m <- r
    i <- a
    r <- 0L
    for (q in seq_along(st$lin)) {
      if (st$lin[[q]]$type == 1 && st$lin[[q]]$id == m) r <- q
    }
    if (r == 0L || sum(st$lin[[r]]$occ) == 1L && st$lin[[r]]$occ[i] == 1L) {
      if (r > 0L) {
        # recolonization of the only island of the non-endemic lineage: it is
        # replaced by the new colonist (its colonization time is reset)
        old <- st$lin[[r]]
        st <- DA_add_node(st, parent = old$node, time = t, kind = 4,
                          side = old$side, clade = old$clade,
                          species = old$id, time_split = t)
      }
      st$n_clades <- st$n_clades + 1L
      st <- DA_add_node(st, parent = 0, time = t, kind = 1, side = 0,
                        clade = st$n_clades, species = m, time_split = t)
      L <- DA_new_lineage(id = m, anc = m, colt = t, type = 1, ana = 0,
                          node = st$n_gen, side = 0, clade = st$n_clades,
                          n = n)
      L$occ[i] <- 1L
      L$S[i, n1] <- 0
      L$S[n1, i] <- 0
      if (r == 0L) {
        st <- DA_push(st, L)
      } else {
        st$lin[[r]] <- L
        st <- DA_clade_singleton(st, old$clade)
      }
    } else {
      L <- st$lin[[r]]
      if (L$occ[i] == 0L) {
        L <- DA_add_island(L, i, n1, cfg)
      } else {
        # recolonization of an island of a widespread non-endemic lineage
        L <- DA_set_pair(L, i, n1, 0, -Inf)
        if (cfg$protracted) {
          L$s[i] <- 0L
          L$stau[i] <- -Inf
        }
        L <- DA_drop_gaps(L, cfg)
      }
      st$lin[[r]] <- L
    }
  } else if (type == 2L) {
    # local extinction on island a
    L <- st$lin[[r]]
    if (sum(L$occ) == 1L) {
      st <- DA_add_node(st, parent = L$node, time = t, kind = 3,
                        side = L$side, clade = L$clade, species = L$id,
                        time_split = t)
      st <- DA_erase(st, r)
      st <- DA_clade_singleton(st, L$clade)
    } else {
      st$lin[[r]] <- DA_remove_island(L, a, cfg)
      st <- DA_check_split(st, r, t, cfg)
    }
  } else if (type == 3L) {
    if (cfg$protracted) {
      st <- DA_within_step(st, r, a, t, cfg)
    } else {
      st <- DA_within_speciation(st, r, a, t, cfg)
    }
  } else if (type == 4L) {
    # dispersal from island a to island b
    L <- st$lin[[r]]
    if (L$occ[b] == 0L) {
      L <- DA_add_island(L, b, a, cfg)
    } else {
      L <- DA_set_pair(L, a, b, 0, -Inf)
      if (cfg$protracted) {
        L$s[b] <- 0L
        L$stau[b] <- -Inf
      }
      L <- DA_drop_gaps(L, cfg)
    }
    st$lin[[r]] <- L
  } else {
    # divergence step of pair (a, b)
    L <- st$lin[[r]]
    new_s <- L$S[a, b] + 1
    L <- DA_set_pair(L, a, b, new_s, if (new_s == 1) t else L$Tau[a, b])
    st$lin[[r]] <- L
    if (new_s == cfg$k) st <- DA_check_split(st, r, t, cfg)
  }
  st
}

#' Within-island speciation (budding, or split of a single-island lineage)
#'
#' @inheritParams DA_apply
#' @param r Lineage.
#' @param i Island.
#' @return Updated state list.
#' @keywords internal
DA_within_speciation <- function(st, r, i, t, cfg) {
  L <- st$lin[[r]]
  st <- DA_add_node(st, parent = L$node, time = t, kind = 2, side = L$side,
                    clade = L$clade, species = NA, time_split = t)
  v <- st$n_gen
  if (sum(L$occ) == 1L && cfg$split_single) {
    # as in DAISIE: two new endemic species replace the parent
    st <- DA_two_new_species(st, L, i, v)
    st$lin[[r]] <- st$new_a
    st <- DA_push(st, st$new_b)
  } else {
    # budding: the parent keeps its identity and range, one new endemic
    # species appears on this island
    L$node <- v
    L$side <- 1
    st$lin[[r]] <- L
    st$maxspecID <- st$maxspecID + 1
    B <- DA_new_lineage(id = st$maxspecID, anc = L$anc, colt = L$colt,
                        type = 3, ana = 0, node = v, side = 2,
                        clade = L$clade, n = cfg$n)
    B$occ[i] <- 1L
    st <- DA_push(st, B)
  }
  st$new_a <- NULL
  st$new_b <- NULL
  st
}

#' Within-island step of the protracted option
#'
#' @description The within-island state of the population on island \code{i}
#'   advances by one; when it reaches \code{k}, the population becomes two new
#'   species on island \code{i}. A lineage on more islands keeps the other
#'   islands (node 1, dated at the step 0 -> 1); the two new species are
#'   separated by node 2 (at the completing step).
#'
#' @inheritParams DA_within_speciation
#' @return Updated state list.
#' @keywords internal
DA_within_step <- function(st, r, i, t, cfg) {
  L <- st$lin[[r]]
  L$s[i] <- L$s[i] + 1L
  if (L$s[i] == 1L) L$stau[i] <- t
  if (L$s[i] < cfg$k) {
    st$lin[[r]] <- L
    return(st)
  }
  if (sum(L$occ) == 1L) {
    st <- DA_add_node(st, parent = L$node, time = t, kind = 2,
                      side = L$side, clade = L$clade, species = NA,
                      time_split = t)
    st <- DA_two_new_species(st, L, i, st$n_gen)
    st$lin[[r]] <- st$new_a
    st <- DA_push(st, st$new_b)
  } else {
    t_start <- max(L$stau[i], st$gen[L$node, "time"])
    st <- DA_add_node(st, parent = L$node, time = t_start, kind = 2,
                      side = L$side, clade = L$clade, species = NA,
                      time_split = t)
    v1 <- st$n_gen
    st <- DA_add_node(st, parent = v1, time = t, kind = 2, side = 2,
                      clade = L$clade, species = NA, time_split = t)
    st <- DA_two_new_species(st, L, i, st$n_gen)
    L$node <- v1
    L$side <- 1
    st$lin[[r]] <- DA_remove_island(L, i, cfg)
    st <- DA_push(st, st$new_a)
    st <- DA_push(st, st$new_b)
    st <- DA_check_split(st, r, t, cfg)
  }
  st$new_a <- NULL
  st$new_b <- NULL
  st
}

#' Two new endemic species on one island, descending from genealogy node v
#'
#' @param st State list.
#' @param L Parent lineage.
#' @param i Island.
#' @param v Genealogy node.
#' @return State list with the new lineages in \code{new_a} and \code{new_b}.
#' @keywords internal
DA_two_new_species <- function(st, L, i, v) {
  n <- length(L$occ)
  for (side in 1:2) {
    st$maxspecID <- st$maxspecID + 1
    x <- DA_new_lineage(id = st$maxspecID, anc = L$anc, colt = L$colt,
                        type = 3, ana = 0, node = v, side = side,
                        clade = L$clade, n = n)
    x$occ[i] <- 1L
    if (side == 1) st$new_a <- x else st$new_b <- x
  }
  st
}

#' Submergence of an island in the simulation
#'
#' @param st State list.
#' @param i Island.
#' @param t Current (forward) time.
#' @param cfg Settings.
#' @return Updated state list.
#' @keywords internal
DA_submerge <- function(st, i, t, cfg) {
  r <- 1L
  while (r <= length(st$lin)) {
    L <- st$lin[[r]]
    if (L$occ[i] == 0L) {
      r <- r + 1L
      next
    }
    if (sum(L$occ) == 1L) {
      st <- DA_add_node(st, parent = L$node, time = t, kind = 3,
                        side = L$side, clade = L$clade, species = L$id,
                        time_split = t)
      st <- DA_erase(st, r)
      st <- DA_clade_singleton(st, L$clade)
      next
    }
    st$lin[[r]] <- DA_remove_island(L, i, cfg)
    st <- DA_check_split(st, r, t, cfg)
    r <- r + 1L
  }
  st
}

#' New lineage of the DAISIE_A simulation
#'
#' @param id,anc,colt,type,ana,node,side,clade Lineage attributes.
#' @param n Number of islands.
#' @return Lineage list with an empty range and no tracked pairs.
#' @keywords internal
DA_new_lineage <- function(id, anc, colt, type, ana, node, side, clade, n) {
  list(id = id, anc = anc, colt = colt, type = type, ana = ana, node = node,
       side = side, clade = clade, occ = integer(n),
       S = matrix(-1, n + 1L, n + 1L), Tau = matrix(-Inf, n + 1L, n + 1L),
       s = integer(n), stau = rep(-Inf, n))
}

#' Nodes (islands of the range, and the mainland for a non-endemic)
#'
#' @param L Lineage.
#' @param n Number of islands.
#' @return Integer vector of node indices (mainland = n + 1).
#' @keywords internal
DA_nodes <- function(L, n) {
  v <- which(L$occ == 1L)
  if (L$type == 1) v <- c(v, n + 1L)
  v
}

#' Set the state of a pair
#'
#' @param L Lineage.
#' @param a,b Nodes.
#' @param s State (-1: not tracked).
#' @param tau Time of the step 0 -> 1.
#' @return Updated lineage.
#' @keywords internal
DA_set_pair <- function(L, a, b, s, tau) {
  L$S[a, b] <- s
  L$S[b, a] <- s
  L$Tau[a, b] <- tau
  L$Tau[b, a] <- tau
  L
}

#' Connected components (breadth-first, in increasing node order)
#'
#' @param nodes Nodes, in increasing order.
#' @param E Logical matrix of edges.
#' @return Component label of each node (0 for nodes not in \code{nodes});
#'   components are numbered in order of their smallest node.
#' @keywords internal
DA_comp <- function(nodes, E) {
  comp <- integer(nrow(E))
  nc <- 0L
  for (v in nodes) {
    if (comp[v] != 0L) next
    nc <- nc + 1L
    comp[v] <- nc
    queue <- v
    h <- 1L
    while (h <= length(queue)) {
      u <- queue[h]
      h <- h + 1L
      for (w in nodes) {
        if (comp[w] == 0L && E[u, w]) {
          comp[w] <- nc
          queue <- c(queue, w)
        }
      }
    }
  }
  comp
}

#' Order of pair labels (state, then time of the step 0 -> 1)
#'
#' @param s1,t1,s2,t2 States and times.
#' @return \code{TRUE} if label 1 is smaller than label 2.
#' @keywords internal
DA_less <- function(s1, t1, s2, t2) {
  s1 < s2 || (s1 == s2 && t1 < t2)
}

#' Path values of all pairs of nodes of a lineage
#'
#' @description The path value of two nodes is the minimum, over all paths of
#'   tracked pairs between them, of the largest label (state, then time) on
#'   the path (Floyd-Warshall on the bottleneck semiring).
#'
#' @param L Lineage.
#' @param nodes Its nodes.
#' @return List with matrices \code{s} and \code{t}.
#' @keywords internal
DA_bottleneck <- function(L, nodes) {
  n1 <- nrow(L$S)
  big <- .Machine$integer.max
  bs <- matrix(big, n1, n1)
  bt <- matrix(Inf, n1, n1)
  for (a in nodes) {
    for (b in nodes) {
      if (a == b) {
        bs[a, b] <- 0
        bt[a, b] <- -Inf
      } else if (L$S[a, b] >= 0) {
        bs[a, b] <- L$S[a, b]
        bt[a, b] <- L$Tau[a, b]
      }
    }
  }
  for (m in nodes) {
    for (a in nodes) {
      if (bs[a, m] == big) next
      for (b in nodes) {
        if (bs[m, b] == big) next
        if (DA_less(bs[a, m], bt[a, m], bs[m, b], bt[m, b])) {
          cs <- bs[m, b]
          ct <- bt[m, b]
        } else {
          cs <- bs[a, m]
          ct <- bt[a, m]
        }
        if (DA_less(cs, ct, bs[a, b], bt[a, b])) {
          bs[a, b] <- cs
          bt[a, b] <- ct
        }
      }
    }
  }
  list(s = bs, t = bt)
}

#' Add an island to the range of a lineage (copy rule)
#'
#' @description The new population on island \code{j} is a copy of its
#'   source \code{src} (an island, or the mainland \code{n + 1}): its state
#'   with every node \code{l} of the range adjacent to \code{j} is that of the
#'   pair (\code{src}, \code{l}), or its path value if that pair is not
#'   tracked, and 0 with the source itself. Gap pairs that are bridged by the
#'   new island are dropped.
#'
#' @param L Lineage.
#' @param j New island.
#' @param src Source node.
#' @param cfg Settings.
#' @return Updated lineage.
#' @keywords internal
DA_add_island <- function(L, j, src, cfg) {
  nodes <- DA_nodes(L, cfg$n)
  B <- DA_bottleneck(L, nodes)
  for (l in nodes) {
    if (!cfg$A1[j, l]) next
    if (l == src) {
      L <- DA_set_pair(L, j, l, 0, -Inf)
    } else if (L$S[src, l] >= 0) {
      L <- DA_set_pair(L, j, l, L$S[src, l], L$Tau[src, l])
    } else {
      L <- DA_set_pair(L, j, l, B$s[src, l], B$t[src, l])
    }
  }
  L$occ[j] <- 1L
  L$s[j] <- 0L
  L$stau[j] <- -Inf
  DA_drop_gaps(L, cfg)
}

#' Drop gap pairs between nodes that are connected by adjacent pairs below k
#'
#' @description A gap pair is removed when its two nodes are connected again
#'   through adjacent pairs that are all below \code{k} (e.g. after the gap
#'   has been refilled, or after a reset), so that removing it can never
#'   disconnect the network of pairs below \code{k}. Called after range
#'   expansions and resets.
#'
#' @param L Lineage.
#' @param cfg Settings.
#' @return Updated lineage.
#' @keywords internal
DA_drop_gaps <- function(L, cfg) {
  nodes <- DA_nodes(L, cfg$n)
  comp <- DA_comp(nodes, cfg$A1 & (L$S >= 0) & (L$S < cfg$k))
  for (a in nodes) {
    for (b in nodes) {
      if (a < b && L$S[a, b] >= 0 && !cfg$A1[a, b] && comp[a] == comp[b]) {
        L <- DA_set_pair(L, a, b, -1, -Inf)
      }
    }
  }
  L
}

#' Remove an island from the range of a lineage (gap rule)
#'
#' @description Drops the pairs with island \code{l}; every two of its
#'   neighbors (nodes with a tracked pair with \code{l}) that are no longer
#'   connected by tracked pairs get a gap pair with the larger of their two
#'   labels with \code{l}.
#'
#' @param L Lineage (with at least two islands).
#' @param l Island.
#' @param cfg Settings.
#' @return Updated lineage.
#' @keywords internal
DA_remove_island <- function(L, l, cfg) {
  nodes <- DA_nodes(L, cfg$n)
  nb <- nodes[nodes != l & L$S[l, nodes] >= 0]
  ls <- L$S[l, ]
  lt <- L$Tau[l, ]
  L$S[l, ] <- -1
  L$S[, l] <- -1
  L$Tau[l, ] <- -Inf
  L$Tau[, l] <- -Inf
  L$occ[l] <- 0L
  L$s[l] <- 0L
  L$stau[l] <- -Inf
  comp <- DA_comp(nodes[nodes != l], L$S >= 0)
  m <- length(nb)
  if (m >= 2) {
    for (x in 1:(m - 1)) {
      for (y in (x + 1):m) {
        a <- nb[x]
        b <- nb[y]
        if (comp[a] == comp[b]) next
        if (DA_less(ls[a], lt[a], ls[b], lt[b])) {
          L <- DA_set_pair(L, a, b, ls[b], lt[b])
        } else {
          L <- DA_set_pair(L, a, b, ls[a], lt[a])
        }
      }
    }
  }
  L
}

#' Restrict a lineage to a set of nodes
#'
#' @param L Lineage.
#' @param P Nodes to keep.
#' @param cfg Settings.
#' @return Lineage with only the islands of \code{P} and the pairs within
#'   \code{P}.
#' @keywords internal
DA_restrict <- function(L, P, cfg) {
  keep <- logical(cfg$n + 1L)
  keep[P] <- TRUE
  L$S[!keep, ] <- -1
  L$S[, !keep] <- -1
  L$Tau[!keep, ] <- -Inf
  L$Tau[, !keep] <- -Inf
  isl <- keep[seq_len(cfg$n)]
  L$occ[!isl] <- 0L
  L$s[!isl] <- 0L
  L$stau[!isl] <- -Inf
  L
}

#' Latest step 0 -> 1 among the tracked pairs between two sets of nodes
#'
#' @param L Lineage.
#' @param P,Q Sets of nodes.
#' @return Time (\code{-Inf} if there is no tracked pair).
#' @keywords internal
DA_cut_tau <- function(L, P, Q) {
  m <- -Inf
  for (a in P) {
    for (b in Q) {
      if (L$S[a, b] >= 0 && L$Tau[a, b] > m) m <- L$Tau[a, b]
    }
  }
  m
}

#' Random permutation (Fisher-Yates, with the same random numbers as C++)
#'
#' @param m Length.
#' @return Permutation of \code{1:m}.
#' @keywords internal
DA_perm <- function(m) {
  x <- seq_len(m)
  if (m >= 2) {
    for (j in m:2) {
      idx <- floor(stats::runif(1) * j) + 1
      tmp <- x[j]
      x[j] <- x[idx]
      x[idx] <- tmp
    }
  }
  x
}

#' Split a lineage if its network of pairs below k is disconnected
#'
#' @param st State list.
#' @param r Lineage.
#' @param t Current (forward) time.
#' @param cfg Settings.
#' @return Updated state list.
#' @keywords internal
DA_check_split <- function(st, r, t, cfg) {
  L <- st$lin[[r]]
  nodes <- DA_nodes(L, cfg$n)
  comp <- DA_comp(nodes, (L$S >= 0) & (L$S < cfg$k))
  nc <- max(comp[nodes])
  if (nc == 1L) return(st)
  pieces <- lapply(seq_len(nc), function(x) nodes[comp[nodes] == x])
  DA_split(st, r, pieces, t, cfg)
}

#' Split a lineage into its pieces
#'
#' @description An endemic lineage becomes one new species per piece. For a
#'   non-endemic lineage the piece with the mainland stays non-endemic (if it
#'   has islands) and the other pieces become new endemic species; if the
#'   mainland piece has no islands, the lineage becomes endemic (anagenesis),
#'   as one species or, with several island pieces, as one new species per
#'   piece. Three or more species from one event are resolved into binary
#'   nodes of zero length, in random order.
#'
#' @param st State list.
#' @param r Lineage.
#' @param pieces List of node sets.
#' @param t Current (forward) time.
#' @param cfg Settings.
#' @return Updated state list.
#' @keywords internal
DA_split <- function(st, r, pieces, t, cfg) {
  n1 <- cfg$n + 1L
  L <- st$lin[[r]]
  if (L$type == 1) {
    pm <- which(vapply(pieces, function(p) n1 %in% p, logical(1)))
    others <- pieces[-pm]
    if (length(pieces[[pm]]) > 1L) {
      ord <- if (length(others) >= 2L) others[DA_perm(length(others))] else others
      return(DA_peel(st, r, ord, length(ord), pieces[[pm]], t, cfg))
    }
    # anagenesis: the mainland separates from all islands
    isl <- unlist(others)
    tau_m <- DA_cut_tau(L, n1, isl)
    st$lin[[r]] <- DA_restrict(L, isl, cfg)
    if (cfg$protracted) st <- DA_set_clade_colt(st, L$clade, tau_m)
    if (length(others) == 1L) {
      st$maxspecID <- st$maxspecID + 1
      st$lin[[r]]$id <- st$maxspecID
      st$lin[[r]]$type <- 2
      st$lin[[r]]$ana <- 1
      return(st)
    }
    pieces <- others
  }
  m <- length(pieces)
  ord <- if (m >= 3L) pieces[DA_perm(m)] else pieces
  st <- DA_peel(st, r, ord, m - 1L, NULL, t, cfg)
  st$maxspecID <- st$maxspecID + 1
  st$lin[[r]]$id <- st$maxspecID
  st$lin[[r]]$type <- 3
  st$lin[[r]]$ana <- 0
  st
}

#' Peel pieces off a lineage, one binary node per piece
#'
#' @param st State list.
#' @param r Lineage.
#' @param ord Pieces in order.
#' @param n_peel Number of pieces to peel off (the first \code{n_peel}).
#' @param extra Nodes that stay with the lineage besides the remaining pieces.
#' @param t Current (forward) time.
#' @param cfg Settings.
#' @return Updated state list.
#' @keywords internal
DA_peel <- function(st, r, ord, n_peel, extra, t, cfg) {
  for (j in seq_len(n_peel)) {
    P <- ord[[j]]
    Q <- c(if (j < length(ord)) unlist(ord[(j + 1):length(ord)]), extra)
    L <- st$lin[[r]]
    t_node <- if (cfg$protracted) {
      max(DA_cut_tau(L, P, Q), st$gen[L$node, "time"])
    } else {
      t
    }
    st <- DA_add_node(st, parent = L$node, time = t_node, kind = 2,
                      side = L$side, clade = L$clade, species = NA,
                      time_split = t)
    v <- st$n_gen
    B <- DA_restrict(L, P, cfg)
    st$maxspecID <- st$maxspecID + 1
    B$id <- st$maxspecID
    B$type <- 3
    B$ana <- 0
    B$node <- v
    B$side <- 2
    L <- DA_restrict(L, Q, cfg)
    L$node <- v
    L$side <- 1
    st$lin[[r]] <- L
    st <- DA_push(st, B)
  }
  st
}

#' Date the colonization of a clade at the start of its divergence from the
#'   mainland (protracted option)
#'
#' @param st State list.
#' @param clade Clade.
#' @param tau Time.
#' @return Updated state list.
#' @keywords internal
DA_set_clade_colt <- function(st, clade, tau) {
  for (q in seq_along(st$lin)) {
    if (st$lin[[q]]$clade == clade) st$lin[[q]]$colt <- tau
  }
  root <- which(st$gen[seq_len(st$n_gen), "kind"] == 1 &
                  st$gen[seq_len(st$n_gen), "clade"] == clade)
  st$gen[root, "time"] <- tau
  st
}

#' Add a node to the genealogy
#'
#' @param st State list.
#' @param parent,time,kind,side,clade,species,time_split Node attributes.
#' @return Updated state; the new node has ID \code{st$n_gen}.
#' @keywords internal
DA_add_node <- function(st, parent, time, kind, side, clade, species,
                        time_split) {
  st$n_gen <- st$n_gen + 1L
  if (st$n_gen > nrow(st$gen)) {
    st$gen <- rbind(st$gen, matrix(NA_real_, nrow = nrow(st$gen),
                                   ncol = ncol(st$gen)))
  }
  st$gen[st$n_gen, ] <- c(st$n_gen, parent, time, kind, side, clade,
                          species, time_split)
  st
}

#' Relabel the last surviving cladogenetic species of a clade
#'
#' @description As in DAISIE, if only one species of a clade is left and it
#'   is of cladogenetic origin, it becomes an anagenetic species with
#'   anagenetic origin "Clado_extinct".
#'
#' @param st State list.
#' @param clade Clade (colonization event) ID.
#' @return Updated state list.
#' @keywords internal
DA_clade_singleton <- function(st, clade) {
  rows <- which(vapply(st$lin, function(x) x$clade == clade, logical(1)))
  if (length(rows) == 1 && st$lin[[rows]]$type == 3) {
    st$lin[[rows]]$type <- 2
    st$lin[[rows]]$ana <- 2
  }
  st
}

#' Emergence times of the islands in forward time
#'
#' @param pars A \code{DAISIE_A_pars} object.
#' @param total_time Simulation time.
#' @return Numeric vector with, for each island, the (forward) time at which
#'   it emerges; 0 if it is as old as the simulation.
#' @keywords internal
DAISIE_A_emergence_times <- function(pars, total_time) {
  if (is.null(pars$island_ages)) return(rep(0, pars$n_islands))
  if (any(pars$island_ages > total_time + 1e-12)) {
    stop("Island ages cannot be larger than the simulation time.")
  }
  pmax(0, total_time - pars$island_ages)
}

#' Submergence times of the islands in forward time
#'
#' @param pars A \code{DAISIE_A_pars} object.
#' @param total_time Simulation time.
#' @return Numeric vector with, for each island, the (forward) time at which
#'   it submerges; \code{Inf} if it still exists.
#' @keywords internal
DAISIE_A_submergence_times <- function(pars, total_time) {
  if (is.null(pars$submergence_ages)) return(rep(Inf, pars$n_islands))
  sub <- pars$submergence_ages
  if (any(sub >= total_time, na.rm = TRUE)) {
    stop("Submergence ages must be smaller than the simulation time.")
  }
  out <- total_time - sub
  out[is.na(out)] <- Inf
  return(out)
}

#' Column names of the per-island species-through-time table
#'
#' @param n_islands Number of islands.
#' @return Character vector.
#' @keywords internal
DAISIE_A_stt_island_names <- function(n_islands) {
  c("Time", paste0(rep(c("nI_", "nA_", "nC_", "nSIE_"), n_islands),
                   rep(seq_len(n_islands), each = 4)))
}

#' Initialize the species-through-time tables
#'
#' @param total_time Simulation time.
#' @param n_islands Number of islands.
#' @return List with the archipelago-level table (\code{Time}, \code{nI},
#'   \code{nA}, \code{nC}, as in DAISIE) and the per-island table.
#' @keywords internal
DAISIE_A_init_stt <- function(total_time, n_islands) {
  tab <- matrix(NA_real_, nrow = 64, ncol = 4)
  colnames(tab) <- c("Time", "nI", "nA", "nC")
  tab[1, ] <- c(total_time, 0, 0, 0)
  isl <- matrix(NA_real_, nrow = 64, ncol = 1 + 4 * n_islands)
  colnames(isl) <- DAISIE_A_stt_island_names(n_islands)
  isl[1, ] <- c(total_time, rep(0, 4 * n_islands))
  list(table = tab, islands = isl, n = 1L)
}

#' Add a row to the species-through-time tables if the counts changed
#'
#' @param stt List of STT tables.
#' @param st State list.
#' @param time_bp Time before present.
#' @param cfg Settings.
#' @return Updated \code{stt}.
#' @keywords internal
DA_stt_row <- function(stt, st, time_bp, cfg) {
  n <- cfg$n
  arch <- numeric(3)
  isl <- numeric(4 * n)
  for (L in st$lin) {
    arch[L$type] <- arch[L$type] + 1
    single <- L$type != 1 && sum(L$occ) == 1L
    for (i in which(L$occ == 1L)) {
      isl[4 * (i - 1) + L$type] <- isl[4 * (i - 1) + L$type] + 1
      if (single) isl[4 * (i - 1) + 4] <- isl[4 * (i - 1) + 4] + 1
    }
  }
  if (all(stt$table[stt$n, 2:4] == arch) &&
      all(stt$islands[stt$n, -1] == isl)) {
    return(stt)
  }
  stt$n <- stt$n + 1L
  if (stt$n > nrow(stt$table)) {
    stt$table <- rbind(stt$table, matrix(NA_real_, nrow = nrow(stt$table),
                                         ncol = ncol(stt$table)))
    stt$islands <- rbind(stt$islands,
                         matrix(NA_real_, nrow = nrow(stt$islands),
                                ncol = ncol(stt$islands)))
  }
  stt$table[stt$n, ] <- c(time_bp, arch)
  stt$islands[stt$n, ] <- c(time_bp, isl)
  stt
}

#' Check the invariants of the state of the DAISIE_A simulation
#'
#' @description Used in testing (\code{options(DAISIE_A.debug = TRUE)}):
#'   stops if a lineage has pairs outside its range, an untracked adjacent
#'   pair, a gap pair within a part connected by adjacent pairs, a state
#'   outside \code{0..k}, a disconnected network of pairs below \code{k}, or if
#'   a mainland species has more than one non-endemic lineage.
#'
#' @param st State list.
#' @param cfg Settings.
#' @return \code{TRUE}, invisibly.
#' @keywords internal
DA_check_invariants <- function(st, cfg) {
  n <- cfg$n
  n1 <- n + 1L
  ne <- integer(0)
  for (r in seq_along(st$lin)) {
    L <- st$lin[[r]]
    fail <- function(msg) stop("lineage ", r, ": ", msg)
    if (sum(L$occ) < 1) fail("empty range")
    if (L$type == 1) ne <- c(ne, L$id)
    nodes <- DA_nodes(L, n)
    innode <- logical(n1)
    innode[nodes] <- TRUE
    if (any(L$S[!innode, ] >= 0) || any(L$S[, !innode] >= 0)) {
      fail("pair outside the range")
    }
    if (!isSymmetric(L$S) || !isSymmetric(L$Tau)) fail("asymmetric")
    if (any(diag(L$S) >= 0)) fail("diagonal pair")
    tr <- L$S >= 0
    if (any(L$S[tr] > cfg$k)) fail("state above k")
    if (any((L$S[tr] == 0) != (L$Tau[tr] == -Inf))) fail("tau inconsistent")
    if (any(L$Tau[!tr] != -Inf)) fail("tau of untracked pair")
    adj <- cfg$A1[nodes, nodes, drop = FALSE]
    if (any(adj & !tr[nodes, nodes, drop = FALSE])) fail("untracked adjacent pair")
    comp_adj <- DA_comp(nodes, cfg$A1 & tr & L$S < cfg$k)
    for (a in nodes) for (b in nodes) {
      if (a < b && tr[a, b] && !cfg$A1[a, b] && comp_adj[a] == comp_adj[b]) {
        fail("gap pair within a part connected by adjacent pairs below k")
      }
    }
    comp <- DA_comp(nodes, tr & L$S < cfg$k)
    if (max(comp[nodes]) != 1) fail("network of pairs below k disconnected")
    if (cfg$protracted) {
      if (any(L$s[L$occ == 1L] >= cfg$k)) fail("within-island state at k")
      if (any(L$s[L$occ == 0L] != 0)) fail("within-island state outside range")
    }
    if (st$gen[L$node, "time"] > st$gen[L$node, "time_split"] + 1e-12 &&
        st$gen[L$node, "kind"] != 1) {
      fail("node dated after its split")
    }
  }
  if (any(duplicated(ne))) stop("two non-endemic lineages of one mainland species")
  if (!is.null(st$slot)) {
    used <- st$slot
    if (length(used) != length(st$lin) || any(duplicated(used)) ||
        any(used %in% st$free_slots) || any(used >= st$next_slot) ||
        !setequal(c(used, st$free_slots), seq_len(st$next_slot) - 1L)) {
      stop("inconsistent slots")
    }
  }
  invisible(TRUE)
}

#' Run the C++ simulation core for several mainland species at once
#'
#' @description Simulates \code{M} mainland species one after the other with
#'   the settings \code{cfg} (with \code{cfg$mainland_n = 1}), with the same
#'   random numbers and results as \code{M} calls of
#'   \code{\link{DAISIE_A_call_cpp}()}, but returns only the results of the
#'   mainland species with at least one event.
#'
#' @param cfg Settings, see \code{\link{DAISIE_A_core_cfg}()}, optionally
#'   with the limits \code{max_lineages} and \code{max_events} per mainland
#'   species and \code{max_total_lineages} and \code{max_total_events} for
#'   the sums over the mainland species (the lineages alive in the current
#'   simulation plus the extant lineages of the finished ones, and all
#'   events). Each simulation gets the remaining amounts as its limits.
#' @param M Number of mainland species.
#' @param names Logical; if \code{FALSE}, the matrices of the results get no
#'   column names (faster for many results).
#' @return A list with \code{results} (the outputs of
#'   \code{\link{DAISIE_A_call_cpp}()} with at least one event),
#'   \code{mainland} (their mainland species numbers), \code{n_done} (number
#'   of mainland species simulated), \code{n_lineages} (extant lineages, summed),
#'   \code{n_events} (summed) and \code{stopped} (\code{TRUE} if a
#'   simulation was stopped by one of the limits; the remaining mainland
#'   species are then not simulated).
#' @keywords internal
DAISIE_A_call_cpp_batch <- function(cfg, M, names = TRUE) {
  out <- .Call("DAISIE_A_sim_batch_cpp", cfg, as.integer(M), PACKAGE = "DAISIE")
  if (!names) return(out)
  stt_names <- DAISIE_A_stt_island_names(cfg$n)
  out$results <- lapply(out$results, function(x) {
    colnames(x$gen) <- .DA_GEN_COLS
    colnames(x$stt_table) <- c("Time", "nI", "nA", "nC")
    colnames(x$stt_islands) <- stt_names
    x
  })
  out
}
