# Lineage configurations of DAISIE_A (version 10, divergence states) for the
# likelihood: the range of a lineage and the states of its tracked pairs, the
# events that change them and what they produce. The rules are those of the
# independent implementation that is checked against the simulation by the
# exact master equation (tests/testthat/helper-DAISIE_A_exact.R), for one
# lineage at a time.
#
# A lineage is a list with
#   type  1 non-endemic (NE), 3 endemic;
#   occ   0/1 vector of length n (its range);
#   S     (n + 1) x (n + 1) matrix of the states of its tracked pairs (node
#         n + 1 is the mainland), -1 = not tracked.

#' Structure of the archipelago for the likelihood
#'
#' @param pars A \code{DAISIE_A_pars} object.
#' @return A list with the number of islands, the adjacency of islands and
#'   mainland, \code{k}, the split option and the structural zeros of the
#'   rates (which colonizations and dispersals are possible).
#' @keywords internal
DA_lik_model <- function(pars) {
  n <- pars$n_islands
  n1 <- n + 1L
  adj <- matrix(FALSE, n1, n1)
  adj[1:n, 1:n] <- pars$adjacency
  adj[n1, 1:n] <- pars$gam > 0
  adj[1:n, n1] <- pars$gam > 0
  diag(adj) <- FALSE
  list(n = n, n1 = n1, adj = adj, k = pars$k,
       split_single = pars$clado_single == "split",
       gam_pos = pars$gam > 0, D_pos = pars$D > 0)
}

DA_lik_nodes <- function(L, m) {
  c(which(L$occ == 1), if (L$type == 1) m$n1)
}

# connected components of the nodes nd; edge(u, w) says whether u and w are
# linked; returns a vector over all nodes (0 for nodes not in nd)
DA_lik_components <- function(nd, edge, m) {
  comp <- integer(m$n1)
  nc <- 0L
  for (v in nd) {
    if (comp[v] != 0L) next
    nc <- nc + 1L
    comp[v] <- nc
    queue <- v
    while (length(queue) > 0) {
      u <- queue[1]
      queue <- queue[-1]
      for (w in nd) {
        if (comp[w] == 0L && edge(u, w)) {
          comp[w] <- nc
          queue <- c(queue, w)
        }
      }
    }
  }
  comp
}

DA_lik_set_pair <- function(L, a, b, s) {
  L$S[a, b] <- s
  L$S[b, a] <- s
  L
}

# drop gap pairs (tracked pairs of non-adjacent nodes) whose nodes are
# connected through adjacent pairs below k
DA_lik_drop_gaps <- function(L, m) {
  nd <- DA_lik_nodes(L, m)
  comp <- DA_lik_components(nd, function(u, w) {
    m$adj[u, w] && L$S[u, w] >= 0 && L$S[u, w] < m$k
  }, m)
  for (a in nd) for (b in nd) {
    if (a < b && L$S[a, b] >= 0 && !m$adj[a, b] && comp[a] == comp[b]) {
      L <- DA_lik_set_pair(L, a, b, -1L)
    }
  }
  L
}

# a new population on j founded from node src (an island or the mainland): the
# copy rule
DA_lik_add_island <- function(L, j, src, m) {
  nd <- DA_lik_nodes(L, m)
  d <- matrix(Inf, m$n1, m$n1)
  for (a in nd) for (b in nd) {
    if (a == b) d[a, b] <- 0 else if (L$S[a, b] >= 0) d[a, b] <- L$S[a, b]
  }
  for (v in nd) for (a in nd) for (b in nd) {
    d[a, b] <- min(d[a, b], max(d[a, v], d[v, b]))
  }
  for (l in nd) {
    if (!m$adj[j, l]) next
    s <- if (l == src) 0L else if (L$S[src, l] >= 0) L$S[src, l] else d[src, l]
    L <- DA_lik_set_pair(L, j, l, as.integer(s))
  }
  L$occ[j] <- 1L
  DA_lik_drop_gaps(L, m)
}

# loss of the population on l, with gap pairs between neighbors of l that are
# no longer connected
DA_lik_remove_island <- function(L, l, m) {
  nd <- DA_lik_nodes(L, m)
  nb <- nd[nd != l & L$S[l, nd] >= 0]
  ls <- L$S[l, ]
  L$S[l, ] <- -1L
  L$S[, l] <- -1L
  L$occ[l] <- 0L
  nd2 <- setdiff(nd, l)
  comp <- DA_lik_components(nd2, function(u, w) L$S[u, w] >= 0, m)
  if (length(nb) >= 2) {
    for (x in 1:(length(nb) - 1)) for (y in (x + 1):length(nb)) {
      a <- nb[x]
      b <- nb[y]
      if (comp[a] != comp[b]) {
        L <- DA_lik_set_pair(L, a, b, max(ls[a], ls[b]))
      }
    }
  }
  L
}

DA_lik_restrict <- function(L, P, m) {
  out <- setdiff(seq_len(m$n1), P)
  L$S[out, ] <- -1L
  L$S[, out] <- -1L
  L$occ[setdiff(seq_len(m$n), P)] <- 0L
  L
}

# the split rule: the lineages that replace L (L itself if the graph of its
# pairs below k is connected); anagenesis gives an endemic (type 3)
DA_lik_split <- function(L, m) {
  nd <- DA_lik_nodes(L, m)
  comp <- DA_lik_components(nd, function(u, w) {
    L$S[u, w] >= 0 && L$S[u, w] < m$k
  }, m)
  pieces <- split(nd, comp[nd])
  if (length(pieces) == 1) return(list(L))
  new_endemic <- function(P) {
    B <- DA_lik_restrict(L, P, m)
    B$type <- 3L
    B
  }
  if (L$type == 1) {
    has_m <- vapply(pieces, function(P) m$n1 %in% P, logical(1))
    main <- pieces[[which(has_m)]]
    others <- pieces[!has_m]
    if (length(main) > 1) {
      return(c(list(DA_lik_restrict(L, main, m)), lapply(others, new_endemic)))
    }
    return(lapply(others, new_endemic))
  }
  lapply(pieces, new_endemic)
}

DA_lik_new_lineage <- function(type, i, m) {
  L <- list(type = as.integer(type), occ = integer(m$n),
            S = matrix(-1L, m$n1, m$n1))
  L$occ[i] <- 1L
  if (type == 1) L <- DA_lik_set_pair(L, i, m$n1, 0L)
  L
}

DA_lik_key <- function(L) {
  paste0(if (L$type == 1) "M" else "E", "/", paste(L$occ, collapse = ""), "/",
         paste(L$S[upper.tri(L$S)], collapse = ","))
}

# index of a rate in the parameter vector of DA_lik_rate_vector()
DA_lik_rate_index <- function(par, i = 0L, j = 0L, n) {
  switch(par,
         alpha = 1L,
         mu = 1L + i,
         lac = 1L + n + i,
         gam = 1L + 2L * n + i,
         D = 1L + 3L * n + (i - 1L) * n + j)
}

# the events of one lineage: a list of (rate index, islands involved, kind,
# outcome lineages); kind "lineages" (the lineages that replace it; none =
# death) or "replace" (recolonization of the only island of a non-endemic:
# the lineage ends and a new non-endemic on the same island starts a new
# clade)
DA_lik_events <- function(L, m) {
  n <- m$n
  out <- list()
  key0 <- DA_lik_key(L)
  add <- function(idx, isl, kind, lins) {
    if (kind == "lineages" && length(lins) == 1 &&
        identical(DA_lik_key(lins[[1]]), key0)) {
      return(invisible(NULL))  # no change
    }
    out[[length(out) + 1]] <<- list(rate = idx, islands = isl, kind = kind,
                                     lineages = lins)
  }
  R <- which(L$occ == 1)
  if (L$type == 1) {
    for (i in which(m$gam_pos)) {
      idx <- DA_lik_rate_index("gam", i, n = n)
      if (L$occ[i] == 0) {
        add(idx, i, "lineages", list(DA_lik_add_island(L, i, m$n1, m)))
      } else if (length(R) == 1) {
        add(idx, i, "replace", list())
      } else if (L$S[i, m$n1] > 0) {
        add(idx, i, "lineages",
            list(DA_lik_drop_gaps(DA_lik_set_pair(L, i, m$n1, 0L), m)))
      }
    }
  }
  for (i in R) {
    idx <- DA_lik_rate_index("mu", i, n = n)
    if (length(R) == 1) {
      add(idx, i, "lineages", list())
    } else {
      add(idx, i, "lineages", DA_lik_split(DA_lik_remove_island(L, i, m), m))
    }
  }
  for (i in R) {
    idx <- DA_lik_rate_index("lac", i, n = n)
    if (length(R) == 1 && m$split_single) {
      add(idx, i, "lineages", list(DA_lik_new_lineage(3, i, m),
                                   DA_lik_new_lineage(3, i, m)))
    } else {
      add(idx, i, "lineages", list(L, DA_lik_new_lineage(3, i, m)))
    }
  }
  for (i in R) {
    for (j in seq_len(n)) {
      if (j == i || !m$D_pos[i, j]) next
      idx <- DA_lik_rate_index("D", i, j, n = n)
      if (L$occ[j] == 0) {
        add(idx, c(i, j), "lineages", list(DA_lik_add_island(L, j, i, m)))
      } else if (L$S[i, j] > 0) {
        add(idx, c(i, j), "lineages",
            list(DA_lik_drop_gaps(DA_lik_set_pair(L, i, j, 0L), m)))
      }
    }
  }
  nd <- DA_lik_nodes(L, m)
  for (a in nd) for (b in nd) {
    if (a < b && L$S[a, b] >= 0 && L$S[a, b] < m$k) {
      L2 <- DA_lik_set_pair(L, a, b, L$S[a, b] + 1L)
      repl <- if (L2$S[a, b] == m$k) DA_lik_split(L2, m) else list(L2)
      add(1L, integer(0), "lineages", repl)
    }
  }
  out
}

#' Enumerate the lineage configurations of the likelihood
#'
#' @description All configurations of endemic and non-endemic lineages that
#'   can be reached from a colonization (and their events), by breadth-first
#'   search. Stops with an error of class \code{DA_lik_too_large} when more
#'   than \code{max_configs} configurations are found.
#'
#' @param m Structure from \code{DA_lik_model()}.
#' @param max_configs Largest number of configurations.
#' @return A list with \code{configs} (lineages), \code{keys}, \code{type}
#'   (1 non-endemic, 3 endemic), \code{events} (per configuration a list of
#'   events whose outcome lineages are given as configuration numbers) and
#'   \code{model}.
#' @keywords internal
DA_lik_enumerate <- function(m, max_configs = Inf) {
  configs <- list()
  keys <- character(0)
  index <- new.env(hash = TRUE)
  id_of <- function(L) {
    if (L$type != 1) L$type <- 3L
    key <- DA_lik_key(L)
    id <- index[[key]]
    if (is.null(id)) {
      id <- length(configs) + 1L
      if (id > max_configs) {
        stop(structure(class = c("DA_lik_too_large", "error", "condition"),
                       list(message = paste0("more than ", max_configs,
                                             " lineage configurations"),
                            call = NULL)))
      }
      configs[[id]] <<- L
      keys[id] <<- key
      index[[key]] <- id
    }
    id
  }
  for (i in which(m$gam_pos)) id_of(DA_lik_new_lineage(1, i, m))
  for (i in seq_len(m$n)) id_of(DA_lik_new_lineage(3, i, m))
  events <- list()
  q <- 1L
  while (q <= length(configs)) {
    ev <- DA_lik_events(configs[[q]], m)
    events[[q]] <- lapply(ev, function(e) {
      e$outcome <- vapply(e$lineages, id_of, 1L)
      e$lineages <- NULL
      e
    })
    q <- q + 1L
  }
  type <- vapply(configs, function(L) L$type, 1L)
  list(configs = configs, keys = keys, type = type, events = events,
       model = m)
}

#' Number of equations of the DAISIE_A likelihood
#'
#' @description Counts the lineage configurations that the likelihood of
#'   \code{\link{DAISIE_A_loglik}()} needs for an archipelago (its layout,
#'   \code{k} and which colonizations and dispersals are possible; the values
#'   of the rates do not matter), and the number of equations
#'   (\eqn{2\times} endemic \eqn{+ 2\times} non-endemic configurations
#'   \eqn{+ 1}; for one island and a finite carrying capacity the one-island
#'   method is used instead, see Details of \code{DAISIE_A_loglik()}).
#'
#' @param pars A \code{DAISIE_A_pars} object.
#' @param max_configs The counting stops (and returns \code{Inf}) above this
#'   number of configurations.
#' @return A list with \code{endemic}, \code{nonendemic} (numbers of
#'   configurations) and \code{equations}.
#' @family DAISIE_A
#' @export
#' @examples
#' pars <- DAISIE_A_create_pars(n_islands = 3, lac = 1, mu = 0.5, gam = 0.01,
#'                              alpha = 1, k = 2, disp = 0.5,
#'                              connectivity = "line")
#' DAISIE_A_loglik_size(pars)
DAISIE_A_loglik_size <- function(pars, max_configs = 1e5) {
  if (!DAISIE_A_are_pars(pars)) {
    stop("'pars' must be created with DAISIE_A_create_pars().")
  }
  st <- tryCatch(DA_lik_enumerate(DA_lik_model(pars), max_configs),
                 DA_lik_too_large = function(e) NULL)
  if (is.null(st)) {
    return(list(endemic = NA, nonendemic = NA, equations = Inf))
  }
  ne <- sum(st$type == 3)
  nm <- sum(st$type == 1)
  list(endemic = ne, nonendemic = nm, equations = 2 * ne + 2 * nm + 1)
}
