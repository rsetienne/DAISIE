# The likelihood of DAISIE_A for one island with a finite carrying capacity,
# for any k, budding or split, by the Q-approach of DAISIE (forward in time):
# the probability of the data up to time t and of the hidden state at t,
#   n  the number of unobserved endemic species,
#   s  the status of the non-endemic lineage (the mainland species on the
#      island): absent ("a"), unobserved in divergence state e ("h:e"), on
#      the observed branch b in state e ("o:b:e"), or the non-endemic species
#      of the clade with an unknown colonization time in state e ("u:e").
# Only the branches of the youngest clade can carry the non-endemic lineage.
# All species of a mainland species (all its clades) count for the
# diversity-dependence factor f = max(0, 1 - N / K) of colonization of the
# island by an absent mainland species and of in-situ speciation;
# recolonization (a new clade that replaces the non-endemic species) is not
# diversity dependent. With k = 1 and clado_single = "split" this is the
# likelihood of DAISIE (ddmodel 11, dd_recolonization = FALSE), with the same
# treatment of missing species (exactly the given number is missing).

#' Q-approach likelihood of one mainland species on one island
#'
#' @inheritParams DA_lik_DE_species
#' @return The log-likelihood.
#' @keywords internal
DA_lik_Q_species <- function(entry, pars, island_age, control) {
  control <- DA_lik_control(control)
  if (pars$n_islands != 1) stop("internal: the Q-approach is for one island")
  lac <- pars$lac
  mu <- pars$mu
  K <- pars$K
  gam0 <- pars$gam
  alpha <- pars$alpha
  k <- pars$k
  split_single <- pars$clado_single == "split"
  if (is.null(entry)) {
    parsed <- list(known = list(), U = NULL)
    m_miss <- 0
  } else {
    parsed <- DA_lik_parse_species(entry, 1L, island_age)
    if (is.null(parsed)) return(-Inf)
    m_miss <- length(entry$missing)
  }
  known <- parsed$known
  J <- length(known)
  hasU <- !is.null(parsed$U)
  # ---- branches
  br <- list()
  S2 <- 0
  for (j in seq_len(J)) {
    nd <- known[[j]]$nodes
    id <- paste0(j, ":", nd$node)
    par <- match(nd$parent, nd$node)
    for (v in seq_len(nrow(nd))) {
      top <- if (is.na(par[v])) known[[j]]$t else nd$age[par[v]]
      if (nd$age[v] > top + 1e-10) stop("A node is older than its parent.")
      ch <- id[which(par == v)]
      if (length(ch) == 1 || length(ch) > 2) {
        return(-Inf)  # one island: only bifurcations are possible
      }
      br[[id[v]]] <- list(clade = j, bottom = max(0, nd$age[v]), top = top,
                          parent = if (is.na(par[v])) NA else id[par[v]],
                          children = ch, tip = !is.na(nd$species[v]),
                          type = nd$type[v])
      if (!is.na(nd$species[v]) && nd$type[v] == "E") S2 <- S2 + 1
    }
  }
  nmax <- if (is.finite(K)) {
    ceiling(K)
  } else {
    control$res + m_miss
  }
  if (S2 + m_miss + hasU + any(vapply(br, function(x) isTRUE(x$type == "I"),
                                       NA)) > nmax + 1e-12 && is.finite(K)) {
    return(-Inf)
  }
  nn <- 0:nmax
  L1 <- nmax + 1
  # ---- the state
  Bset <- character(0)   # observed branches present
  Bcur <- character(0)   # branches of the youngest clade
  allowU <- hasU && J == 0
  cols <- c("a", paste0("h:", 0:(k - 1)), if (allowU) paste0("u:", 0:(k - 1)))
  Q <- matrix(0, L1, length(cols), dimnames = list(NULL, cols))
  Q[1, "a"] <- 1
  logscale <- 0
  island_exists <- function(age) {
    a <- if (is.null(pars$island_ages)) Inf else pars$island_ages
    s <- if (is.null(pars$submergence_ages)) NA else pars$submergence_ages
    age < a && (is.na(s) || age > s)
  }
  # N, f and the number of observed endemic branches per column
  colinfo <- function(cols) {
    typ <- substr(cols, 1, 1)
    list(typ = typ,
         e = suppressWarnings(as.integer(sub(".*:", "", cols))),
         b = ifelse(typ == "o", sub("^o:(.*):[0-9]+$", "\\1", cols), NA))
  }
  fvec <- function(n, typ) {
    N <- length(Bset) + n + (typ == "h") + (typ == "u")
    pmax(0, 1 - N / K)
  }
  generator <- function(age) {
    gam <- if (island_exists(age)) gam0 else 0
    ci <- colinfo(cols)
    S <- length(cols)
    from <- integer(0); to <- integer(0); rate <- numeric(0)
    out <- numeric(L1 * S)
    idx <- function(n, s) n + L1 * (s - 1)  # 0-based
    # a transition at rate r_in into t (NA: none) and an outflow r_out (the
    # rate of the event; for an event on an observed branch the inflow is
    # the sum over the outcomes that continue the branch, as in DAISIE)
    add <- function(fr, t, r, r_out = r) {
      ok <- r_out > 0
      out[fr[ok] + 1] <<- out[fr[ok] + 1] + r_out[ok]
      keep <- r > 0 & !is.na(t)
      from <<- c(from, fr[keep]); to <<- c(to, t[keep]); rate <<- c(rate, r[keep])
    }
    col_of <- function(name) match(name, cols)
    up <- function(n, d) ifelse(n + d <= nmax, n + d, NA)
    for (s in seq_len(S)) {
      typ <- ci$typ[s]
      e <- ci$e[s]
      f <- fvec(nn, typ)
      kE <- length(Bset) - (typ == "o")
      fr <- idx(nn, s)
      # hidden endemics
      add(fr, idx(nn - 1, s), mu * nn)
      tt <- up(nn, 1)
      add(fr, idx(tt, s), lac * f * nn)
      # observed endemic branches: speciation with an unobserved daughter;
      # their extinction is not allowed
      add(fr, idx(tt, s), 2 * lac * f * kE, lac * f * kE)
      add(fr, NA, rep(0, L1), rep(mu * kE, L1))
      if (typ == "a") {
        add(fr, idx(nn, col_of("h:0")), gam * f)
        # the colonist can also be the clade with an unknown colonization
        # time (the same event)
        if (allowU) add(fr, idx(nn, col_of("u:0")), gam * f, 0 * f)
      } else if (typ == "h") {
        add(fr, idx(nn, col_of("a")), rep(mu, L1))
        if (split_single) {
          add(fr, idx(up(nn, 2), col_of("a")), lac * f)
        } else {
          add(fr, idx(tt, s), lac * f)
        }
        if (e + 1 < k) {
          add(fr, idx(nn, col_of(paste0("h:", e + 1))), rep(alpha, L1))
        } else {
          add(fr, idx(tt, col_of("a")), rep(alpha, L1))
        }
        if (e > 0) add(fr, idx(nn, col_of("h:0")), rep(gam, L1))
        if (allowU) add(fr, idx(nn, col_of("u:0")), rep(gam, L1), rep(0, L1))
      } else if (typ == "o") {
        b <- ci$b[s]
        add(fr, NA, rep(0, L1), rep(mu, L1))
        if (split_single) {
          add(fr, idx(tt, col_of("a")), 2 * lac * f, lac * f)
        } else {
          add(fr, idx(tt, s), lac * f)
          add(fr, idx(nn, col_of(paste0("h:", e))), lac * f, 0 * f)
        }
        if (e + 1 < k) {
          add(fr, idx(nn, col_of(paste0("o:", b, ":", e + 1))),
              rep(alpha, L1))
        } else {
          add(fr, idx(nn, col_of("a")), rep(alpha, L1))
        }
        add(fr, NA, rep(0, L1), rep(gam, L1))
      } else if (typ == "u") {
        add(fr, NA, rep(0, L1), rep(mu, L1))
        if (split_single) {
          add(fr, NA, 0 * f, lac * f)
        } else {
          add(fr, idx(tt, s), lac * f)
        }
        if (e + 1 < k) {
          add(fr, idx(nn, col_of(paste0("u:", e + 1))), rep(alpha, L1))
        } else {
          add(fr, NA, rep(0, L1), rep(alpha, L1))
        }
        add(fr, NA, rep(0, L1), rep(gam, L1))
      }
    }
    nonzero <- which(out > 0)
    list(target = as.integer(c(to, nonzero - 1L)),
         coef = c(rate, -out[nonzero]),
         fstart = as.integer(0:(length(to) + length(nonzero))),
         fidx = as.integer(c(from, nonzero - 1L)))
  }
  rescale <- function() {
    M <- sum(Q)
    if (!(M > 0)) return(FALSE)
    Q <<- Q / M
    logscale <<- logscale + log(M)
    TRUE
  }
  ne_cols <- function() c(paste0("o:", rep(Bcur, each = k), ":", 0:(k - 1)))
  # ---- events, in forward time (decreasing age)
  ev_age <- c(vapply(known, function(x) x$t, 1),
              vapply(br, function(x) if (x$tip) NA_real_ else x$bottom, 1))
  ev_kind <- c(rep("col", J), rep("node", length(br)))
  ev_id <- c(as.character(seq_len(J)), names(br))
  keep <- !is.na(ev_age)
  ev_age <- ev_age[keep]; ev_kind <- ev_kind[keep]; ev_id <- ev_id[keep]
  extra <- c(pars$island_ages, pars$submergence_ages)
  extra <- extra[!is.na(extra) & extra > 0 & extra < island_age]
  ev_age <- c(ev_age, extra, 0)
  ev_kind <- c(ev_kind, rep("break", length(extra)), "end")
  ev_id <- c(ev_id, rep("", length(extra)), "")
  # colonizations before nodes at the same age, then nodes by depth
  depth <- vapply(ev_id, function(b) {
    if (is.null(br[[b]])) return(0)
    d <- 0
    x <- br[[b]]
    while (!is.na(x$parent)) { d <- d + 1; x <- br[[x$parent]] }
    d
  }, 1)
  ord <- order(-ev_age, match(ev_kind, c("col", "node", "break", "end")),
               depth)
  ev_age <- ev_age[ord]; ev_kind <- ev_kind[ord]; ev_id <- ev_id[ord]
  age <- island_age
  for (q in seq_along(ev_age)) {
    a1 <- ev_age[q]
    if (a1 < age) {
      tp <- list(generator((age + a1) / 2))
      y <- DA_lik_integrate(as.vector(Q), island_age - age, island_age - a1,
                            tp, matrix(0L, 1, 2), control)
      Q[] <- pmax(y, 0)
      if (!rescale()) return(-Inf)
      age <- a1
    }
    if (ev_kind[q] == "col") {
      j <- as.integer(ev_id[q])
      rb <- names(br)[vapply(br, function(x) x$clade == j && is.na(x$parent),
                             NA)]
      gam <- if (island_exists(a1)) gam0 else 0
      f <- fvec(nn, "a")
      new_o <- gam * f * Q[, "a"] +
        gam * rowSums(Q[, paste0("h:", 0:(k - 1)), drop = FALSE])
      Bset <- c(Bset, rb)
      Bcur <- rb
      if (hasU && j == J) allowU <- TRUE
      new <- c("a", paste0("h:", 0:(k - 1)), ne_cols(),
               if (allowU) paste0("u:", 0:(k - 1)))
      Q <- matrix(0, L1, length(new), dimnames = list(NULL, new))
      cols <- new
      Q[, paste0("o:", rb, ":0")] <- new_o
    } else if (ev_kind[q] == "node") {
      p <- ev_id[q]
      ch <- br[[p]]$children
      ci <- colinfo(cols)
      Qn <- Q
      for (s in seq_along(cols)) Qn[, s] <- lac * fvec(nn, ci$typ[s]) * Q[, s]
      Bset2 <- c(setdiff(Bset, p), ch)
      if (p %in% Bcur) {
        Bcur <- c(setdiff(Bcur, p), ch)
        new <- c("a", paste0("h:", 0:(k - 1)), ne_cols(),
                 if (allowU) paste0("u:", 0:(k - 1)))
        Q2 <- matrix(0, L1, length(new), dimnames = list(NULL, new))
        keep <- intersect(cols, new)
        Q2[, keep] <- Qn[, keep]
        for (e in 0:(k - 1)) {
          x <- Qn[, paste0("o:", p, ":", e)]
          if (split_single) {
            Q2[, "a"] <- Q2[, "a"] + x
          } else {
            Q2[, paste0("o:", ch[1], ":", e)] <- 0.5 * x
            Q2[, paste0("o:", ch[2], ":", e)] <- 0.5 * x
          }
        }
        Q <- Q2
        cols <- new
      } else {
        Q <- Qn
      }
      Bset <- Bset2
    } else if (ev_kind[q] == "break") {
      if (!is.null(pars$submergence_ages) &&
          isTRUE(abs(pars$submergence_ages - a1) < 1e-12)) {
        if (length(Bset) > 0) return(-Inf)
        tot <- sum(Q)
        Q[] <- 0
        Q[1, "a"] <- tot
      }
    }
    if (!rescale()) return(-Inf)
  }
  # ---- the present
  tipI <- names(br)[vapply(br, function(x) x$tip && x$type == "I", NA)]
  if (m_miss > nmax) return(-Inf)
  r <- m_miss + 1
  val <- if (length(tipI) == 1) {
    sum(Q[r, paste0("o:", tipI, ":", 0:(k - 1))])
  } else if (hasU) {
    sum(Q[r, paste0("u:", 0:(k - 1))])
  } else {
    Q[r, "a"]
  }
  if (!(val > 0)) return(-Inf)
  as.numeric(log(val) + logscale - lchoose(S2 + m_miss, m_miss))
}
