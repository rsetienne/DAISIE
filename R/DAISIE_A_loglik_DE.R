# The likelihood of DAISIE_A without diversity dependence (K = Inf), for any
# number of islands, by D-E equations over lineage configurations (range and
# states of the tracked pairs, see DAISIE_A_loglik_configs.R).
#
# Per mainland species, backward in time from the present:
#   E_c  (endemic configuration c) probability that an endemic lineage in c
#        has no observed descendants;
#   F_c  (non-endemic configuration c) the probability (density) of the data
#        of the clades that are colonized later, given that the non-endemic
#        lineage (the mainland species on the archipelago) is in c and has no
#        observed descendants in its own clade;
#   A    the same when the mainland species is absent from the archipelago;
# and per observed branch
#   DE_c the probability density of the subtree of the branch when the branch
#        is an endemic lineage in c;
#   DM_c the same when the branch is the non-endemic lineage in c (with the
#        data of the clades that are colonized later).
# There is at most one non-endemic lineage per mainland species (the mainland
# species itself), and only the youngest clade can hold it. An event of a
# lineage gives zero or more lineages (its outcomes); an unobserved outcome
# contributes E (endemic) or F (non-endemic), and when a non-endemic parent
# leaves no non-endemic outcome, A. Recolonization of a single-island
# non-endemic starts a new clade (F of the colonist, or the observed clade at
# its colonization time). A node of the tree is an event with two (or more)
# outcomes on the observed branches (ClaSSE convention: the sum over the
# assignments of outcomes to the daughter branches divided by 2).
# Recolonization of the single island of a non-endemic that is on an observed
# branch would end the branch, and contributes nothing.
#
# The rates are those of DA_lik_rate_index(); island emergence sets the
# colonization of and dispersal to an island that does not exist yet to 0;
# submergence of an island is the loss of all its populations at once (the
# outcomes of local extinction).

# ---- terms ------------------------------------------------------------------

# a set of terms as vectors: target, rate index (0: none), multiplier and
# factors (list); slot indices are 0-based, global ones in branch templates
# are coded as -(slot + 1)
DA_lik_terms <- function() {
  list(target = integer(0), ridx = integer(0), mult = numeric(0),
       fac = list())
}

DA_lik_terms_bind <- function(parts) {
  parts <- parts[!vapply(parts, is.null, NA)]
  list(target = unlist(lapply(parts, `[[`, "target"), use.names = FALSE),
       ridx = unlist(lapply(parts, `[[`, "ridx"), use.names = FALSE),
       mult = unlist(lapply(parts, `[[`, "mult"), use.names = FALSE),
       fac = unlist(lapply(parts, `[[`, "fac"), recursive = FALSE,
                    use.names = FALSE))
}

# terms with the rates filled in (terms with a zero coefficient dropped), in
# the form of the C++ integrator
DA_lik_terms_eval <- function(terms, rates) {
  coef <- terms$mult * ifelse(terms$ridx > 0, rates[pmax(1, terms$ridx)], 1)
  keep <- coef != 0
  nf <- lengths(terms$fac)[keep]
  list(target = as.integer(terms$target[keep]),
       coef = as.numeric(coef[keep]),
       fstart = as.integer(c(0, cumsum(nf))),
       fidx = as.integer(unlist(terms$fac[keep], use.names = FALSE)))
}

#' Structure of the D-E likelihood
#'
#' @description The configurations, their events and the terms of the
#'   equations, which do not depend on the values of the rates (only on which
#'   rates are zero).
#' @param m Structure from \code{DA_lik_model()}.
#' @param max_configs Largest number of configurations.
#' @return A list (class \code{DA_lik_DE_structure}).
#' @keywords internal
DA_lik_DE_structure <- function(m, max_configs = Inf) {
  st <- DA_lik_enumerate(m, max_configs)
  N <- length(st$configs)
  type <- st$type
  isM <- type == 1
  iE <- which(!isM)
  iM <- which(isM)
  NE <- length(iE)
  NM <- length(iM)
  posE <- integer(N)
  posE[iE] <- seq_len(NE)
  posM <- integer(N)
  posM[iM] <- seq_len(NM)
  # slots (0-based)
  gE <- posE - 1L                 # global E of endemic configurations
  gF <- NE + posM - 1L            # global F of non-endemic configurations
  gA <- NE + NM                   # global A
  lDE <- posE - 1L                # branch DE
  lDM <- NE + posM - 1L           # branch DM
  lU <- posM - 1L                 # U branch
  G <- function(s) -(s + 1L)      # global slot in a branch template
  col <- rep(NA_integer_, m$n)
  for (i in which(m$gam_pos)) {
    col[i] <- match(DA_lik_key(DA_lik_new_lineage(1, i, m)), st$keys)
  }
  occ <- t(vapply(st$configs, function(L) as.integer(L$occ), integer(m$n)))
  if (m$n == 1) occ <- matrix(occ, ncol = 1)
  range_str <- apply(occ, 1, paste, collapse = "")
  # unobserved factor of an outcome (global slot)
  X <- function(o) ifelse(isM[o], gF[o], gE[o])
  glob <- list()
  bran_DE <- list()
  bran_DM <- list()
  utpl <- list()
  repl <- vector("list", N)
  for (c in seq_len(N)) {
    ev <- st$events[[c]]
    tg <- integer(0); ri <- integer(0); mu <- numeric(0); fa <- list()
    btg <- integer(0); bri <- integer(0); bmu <- numeric(0); bfa <- list()
    utg <- integer(0); uri <- integer(0); umu <- numeric(0); ufa <- list()
    add_g <- function(t, r, x, f) {
      tg[length(tg) + 1] <<- t; ri[length(ri) + 1] <<- r
      mu[length(mu) + 1] <<- x; fa[[length(fa) + 1]] <<- as.integer(f)
    }
    add_b <- function(t, r, x, f) {
      btg[length(btg) + 1] <<- t; bri[length(bri) + 1] <<- r
      bmu[length(bmu) + 1] <<- x; bfa[[length(bfa) + 1]] <<- as.integer(f)
    }
    add_u <- function(t, r, x, f) {
      utg[length(utg) + 1] <<- t; uri[length(uri) + 1] <<- r
      umu[length(umu) + 1] <<- x; ufa[[length(ufa) + 1]] <<- as.integer(f)
    }
    for (e in ev) {
      r <- e$rate
      O <- e$outcome
      if (!isM[c]) {
        add_g(gE[c], r, -1, gE[c])
        add_g(gE[c], r, 1, X(O))
        add_b(lDE[c], r, -1, lDE[c])
        for (j in seq_along(O)) {
          add_b(lDE[c], r, 1, c(lDE[O[j]], G(X(O[-j]))))
        }
        next
      }
      add_g(gF[c], r, -1, gF[c])
      add_b(lDM[c], r, -1, lDM[c])
      add_u(lU[c], r, -1, lU[c])
      if (e$kind == "replace") {
        i <- e$islands[1]
        add_g(gF[c], r, 1, gF[col[i]])
        # the colonist is the unknown-time clade U
        add_u(G(gF[c]), r, 1, lU[col[i]])
        repl[[c]] <- rbind(repl[[c]], c(r, col[i]))
        next
      }
      hasM <- any(isM[O])
      add_g(gF[c], r, 1, c(X(O), if (!hasM) gA))
      for (j in seq_along(O)) {
        oth <- O[-j]
        if (isM[O[j]]) {
          add_b(lDM[c], r, 1, c(lDM[O[j]], G(X(oth))))
          add_u(lU[c], r, 1, c(lU[O[j]], G(X(oth))))
        } else {
          add_b(lDM[c], r, 1,
                c(lDE[O[j]], G(X(oth)), if (!any(isM[oth])) G(gA)))
        }
      }
    }
    glob[[c]] <- list(target = tg, ridx = ri, mult = mu, fac = fa)
    if (isM[c]) {
      bran_DM[[c]] <- list(target = btg, ridx = bri, mult = bmu, fac = bfa)
      utpl[[c]] <- list(target = utg, ridx = uri, mult = umu, fac = ufa)
    } else {
      bran_DE[[c]] <- list(target = btg, ridx = bri, mult = bmu, fac = bfa)
    }
  }
  # A: colonization of the archipelago
  aterms <- DA_lik_terms()
  for (i in which(m$gam_pos)) {
    r <- DA_lik_rate_index("gam", i, n = m$n)
    aterms <- DA_lik_terms_bind(list(aterms, list(
      target = c(gA, gA), ridx = c(r, r), mult = c(-1, 1),
      fac = list(gA, gF[col[i]]))))
    # the colonist is the unknown-time clade U
    utpl[[N + i]] <- list(target = G(gA), ridx = r, mult = 1,
                          fac = list(lU[col[i]]))
  }
  tpl <- list(
    glob = DA_lik_terms_bind(c(glob, list(aterms))),
    DE = DA_lik_terms_bind(bran_DE),
    full = DA_lik_terms_bind(c(bran_DE, bran_DM)),
    U = DA_lik_terms_bind(utpl)
  )
  # node table: events with at least two outcomes
  node_ev <- list()
  for (c in seq_len(N)) {
    for (e in st$events[[c]]) {
      if (e$kind == "lineages" && length(e$outcome) >= 2) {
        node_ev[[length(node_ev) + 1]] <- list(parent = c, rate = e$rate,
                                               outcome = e$outcome)
      }
    }
  }
  # the same for two daughters as a table: per assignment of two outcomes to
  # the two daughters (ordered), with the other outcomes and whether A is a
  # factor (a non-endemic parent without non-endemic outcome)
  rows <- list()
  for (e in node_ev) {
    O <- e$outcome
    for (j in seq_along(O)) for (l in seq_along(O)) {
      if (j == l) next
      rows[[length(rows) + 1]] <- list(
        p = e$parent, r = e$rate, o1 = O[j], o2 = O[l],
        oth = O[-c(j, l)], needA = isM[e$parent] && !any(isM[O]))
    }
  }
  node2 <- list(p = vapply(rows, `[[`, 1L, "p"),
                r = vapply(rows, `[[`, 1L, "r"),
                o1 = vapply(rows, `[[`, 1L, "o1"),
                o2 = vapply(rows, `[[`, 1L, "o2"),
                oth = lapply(rows, `[[`, "oth"),
                needA = vapply(rows, `[[`, NA, "needA"))
  # total rate of the events of each configuration, per rate
  out_rate <- lapply(seq_len(N), function(c) {
    vapply(st$events[[c]], function(e) e$rate, 1L)
  })
  # local extinction per island (for submergence): the inflow terms of the
  # mu_i events with multiplier 1 and no rate
  sub <- lapply(seq_len(m$n), function(i) {
    ri <- DA_lik_rate_index("mu", i, n = m$n)
    pick <- function(T) {
      k <- which(T$ridx == ri & T$mult > 0)
      list(target = T$target[k], ridx = rep(0L, length(k)),
           mult = rep(1, length(k)), fac = T$fac[k])
    }
    list(glob = pick(tpl$glob), DE = pick(tpl$DE), full = pick(tpl$full),
         U = pick(tpl$U),
         configs = which(occ[, i] == 1))
  })
  structure(list(model = m, N = N, type = type, isM = isM, iE = iE, iM = iM,
                 NE = NE, NM = NM, posE = posE, posM = posM, col = col,
                 occ = occ, range = range_str, keys = st$keys,
                 configs = st$configs, events = st$events,
                 tpl = tpl, node_ev = node_ev, node2 = node2,
                 out_rate = out_rate, repl = repl, sub = sub,
                 slots = list(gE = gE, gF = gF, gA = gA, lDE = lDE,
                              lDM = lDM, lU = lU)),
            class = "DA_lik_DE_structure")
}

# the rates in the order of DA_lik_rate_index(), with colonization of and
# dispersal to the islands that do not exist at backward time t set to 0
DA_lik_rate_vector <- function(pars, t = 0) {
  n <- pars$n_islands
  gam <- pars$gam
  D <- pars$D
  exists <- DA_lik_island_exists(pars, t)
  gam[!exists] <- 0
  D[, !exists] <- 0
  c(pars$alpha, pars$mu, pars$lac, gam, as.vector(t(D)))
}

DA_lik_island_exists <- function(pars, t) {
  n <- pars$n_islands
  age <- if (is.null(pars$island_ages)) rep(Inf, n) else pars$island_ages
  sub <- if (is.null(pars$submergence_ages)) rep(NA, n) else
    pars$submergence_ages
  sub[is.na(sub)] <- -Inf
  t < age & t > sub
}

# ---- the integrator ----------------------------------------------------------

DA_lik_integrate <- function(y, t0, t1, tpls, inst, control) {
  if (!(t1 > t0)) return(y)
  out <- .Call("DAISIE_A_terms_integrate_cpp", as.numeric(y),
               as.numeric(c(t0, t1)), tpls, inst,
               list(atol = control$atol, rtol = control$rtol,
                    method = control$method,
                    max_steps = control$max_steps),
               PACKAGE = "DAISIE")
  as.numeric(out)
}

DA_lik_rhs <- function(y, tpls, inst) {
  .Call("DAISIE_A_terms_rhs_cpp", as.numeric(y), tpls, inst,
        PACKAGE = "DAISIE")
}

DA_lik_control <- function(control = list()) {
  def <- list(atol = 1e-12, rtol = 1e-8, method = "dopri5",
              max_steps = 1e7, max_decay = 30, res = 100)
  def[names(control)] <- control
  def
}

# ---- data of one mainland species ----------------------------------------------

# parse and check the data of one mainland species: the clades with a known
# colonization time (oldest first) and the clade of one non-endemic species
# with an unknown colonization time (U)
DA_lik_parse_species <- function(entry, n, island_age) {
  clades <- entry$clades
  known <- list()
  U <- NULL
  for (cl in clades) {
    nd <- as.data.frame(cl$nodes, stringsAsFactors = FALSE)
    tips <- which(!is.na(nd$species))
    if (length(tips) == 0) stop("A clade without species.")
    rng <- nd$range[tips]
    if (any(is.na(rng)) || any(nchar(rng) != n) ||
        any(grepl("[^01]", rng)) || any(!grepl("1", rng))) {
      stop("The ranges of the species must be strings of ", n,
           " zeros and ones with at least one 1.")
    }
    if (any(!nd$type[tips] %in% c("I", "E"))) {
      stop("The type of a species must be \"I\" or \"E\".")
    }
    if (any(abs(nd$age[tips]) > 1e-10)) {
      stop("The species (tips) must have age 0.")
    }
    if (is.na(cl$colonisation_time)) {
      if (length(tips) != 1 || nd$type[tips] != "I") {
        stop("An unknown colonization time (NA) is supported only for a ",
             "clade that consists of one non-endemic species.")
      }
      if (!is.null(U)) return(NULL)  # two non-endemic species: impossible
      U <- list(range = rng)
      next
    }
    if (cl$colonisation_time > island_age + 1e-10) {
      stop("A colonization time is older than the archipelago.")
    }
    known[[length(known) + 1]] <- list(t = min(cl$colonisation_time,
                                               island_age), nodes = nd)
  }
  if (length(known) > 0) {
    known <- known[order(-vapply(known, function(x) x$t, 1))]
  }
  n_I <- sum(vapply(known, function(x) sum(x$nodes$type == "I", na.rm = TRUE),
                    1)) + !is.null(U)
  if (n_I > 1) return(NULL)
  # only the youngest clade can hold the non-endemic species
  if (length(known) > 1) {
    for (j in seq_len(length(known) - 1)) {
      if (any(known[[j]]$nodes$type == "I", na.rm = TRUE)) return(NULL)
    }
  }
  if (!is.null(U) && length(known) > 0 &&
      any(known[[length(known)]]$nodes$type == "I", na.rm = TRUE)) {
    return(NULL)
  }
  list(known = known, U = U)
}

# sampling fractions per range of the endemic species of one mainland species
DA_lik_sampling <- function(entry, parsed, st) {
  obs <- unlist(lapply(parsed$known, function(x) {
    nd <- x$nodes
    nd$range[!is.na(nd$species) & nd$type == "E"]
  }))
  miss <- entry$missing
  rho <- rep(1, st$N)
  if (length(miss) == 0) return(rho)
  if (any(is.na(miss))) {
    r <- length(obs) / (length(obs) + length(miss))
    rho[!st$isM] <- r
    return(rho)
  }
  for (R in unique(miss)) {
    a <- sum(obs == R)
    b <- sum(miss == R)
    rho[!st$isM & st$range == R] <- a / (a + b)
  }
  rho
}

# ---- the likelihood of one mainland species ------------------------------------

#' D-E likelihood of one mainland species
#'
#' @param entry Element of the datalist (a mainland species with species on
#'   the archipelago), or \code{NULL} for the probability that a mainland
#'   species has no descendants on the archipelago.
#' @param pars A \code{DAISIE_A_pars} object.
#' @param st Structure from \code{DA_lik_DE_structure()}.
#' @param island_age Age of the archipelago.
#' @param control List of integration settings, see
#'   \code{\link{DAISIE_A_loglik}()}.
#' @return The log-likelihood.
#' @keywords internal
DA_lik_DE_species <- function(entry, pars, st, island_age, control) {
  control <- DA_lik_control(control)
  n <- pars$n_islands
  NE <- st$NE
  NM <- st$NM
  sl <- st$slots
  isM <- st$isM
  if (is.null(entry)) {
    parsed <- list(known = list(), U = NULL)
    rho <- rep(1, st$N)
  } else {
    parsed <- DA_lik_parse_species(entry, n, island_age)
    if (is.null(parsed)) return(-Inf)
    rho <- DA_lik_sampling(entry, parsed, st)
  }
  known <- parsed$known
  J <- length(known)
  # ---- branches
  br <- list()
  for (j in seq_len(J)) {
    nd <- known[[j]]$nodes
    id <- paste0(j, ":", nd$node)
    par <- match(nd$parent, nd$node)
    for (v in seq_len(nrow(nd))) {
      top <- if (is.na(par[v])) known[[j]]$t else nd$age[par[v]]
      if (nd$age[v] > top + 1e-10) stop("A node is older than its parent.")
      br[[id[v]]] <- list(clade = j, node = nd$node[v],
                          bottom = max(0, nd$age[v]),
                          top = top, parent = if (is.na(par[v])) NA else
                            id[par[v]],
                          children = id[which(par == v)],
                          tip = !is.na(nd$species[v]),
                          range = nd$range[v], type = nd$type[v])
    }
  }
  # ---- initial values
  E0 <- 1 - rho[!isM]
  glob <- c(E0, rep(0, NM), if (is.null(parsed$U)) 1 else 0)
  ls_A <- 0
  # active branches: values (DE only, or DE and DM), log scale, mode
  act <- list()
  new_tip <- function(b, dm) {
    x <- br[[b]]
    hit <- st$range == x$range
    if (x$type == "E") {
      v <- c(rho[!isM] * hit[!isM], if (dm) rep(0, NM))
    } else {
      v <- c(rep(0, NE), if (dm) as.numeric(hit[isM]) else
        stop("internal: non-endemic tip in an old clade"))
    }
    list(v = v, ls = 0, dm = dm)
  }
  current <- J  # the clade whose branches carry DM
  for (b in names(br)) {
    if (br[[b]]$tip) act[[b]] <- new_tip(b, br[[b]]$clade == current)
  }
  Uv <- if (!is.null(parsed$U)) as.numeric((st$range == parsed$U$range)[isM])
  # ---- times
  rates_at <- function(t) DA_lik_rate_vector(pars, t)
  breaks <- c(pars$island_ages, pars$submergence_ages)
  breaks <- breaks[!is.na(breaks) & breaks > 0 & breaks < island_age]
  sub_t <- pars$submergence_ages
  node_t <- vapply(br, function(x) if (x$tip) NA_real_ else x$bottom, 1)
  col_t <- vapply(known, function(x) x$t, 1)
  times <- sort(unique(c(0, node_t[!is.na(node_t)], col_t, breaks,
                         island_age)))
  times <- times[times <= island_age]
  rmax <- max(vapply(c(0, breaks), function(t) {
    r <- rates_at(t)
    max(vapply(st$out_rate, function(k) sum(r[k]), 1))
  }, 1))
  # ---- helpers
  assemble <- function(tp) {
    nb <- length(act)
    y <- glob
    inst <- matrix(0L, 0, 2)
    inst <- rbind(inst, c(0L, 0L))
    off <- length(glob)
    for (b in names(act)) {
      inst <- rbind(inst, c(if (act[[b]]$dm) 2L else 1L, as.integer(off)))
      y <- c(y, act[[b]]$v)
      off <- off + length(act[[b]]$v)
    }
    if (!is.null(Uv)) {
      inst <- rbind(inst, c(3L, as.integer(off)))
      y <- c(y, Uv)
    }
    list(y = y, inst = inst)
  }
  disassemble <- function(y) {
    G <- length(glob)
    glob <<- y[seq_len(G)]
    off <- G
    for (b in names(act)) {
      k <- length(act[[b]]$v)
      act[[b]]$v <<- y[off + seq_len(k)]
      off <- off + k
    }
    if (!is.null(Uv)) Uv <<- y[off + seq_len(NM)]
  }
  rescale <- function() {
    for (b in names(act)) {
      M <- max(abs(act[[b]]$v))
      if (M > 0 && is.finite(M)) {
        act[[b]]$v <<- act[[b]]$v / M
        act[[b]]$ls <<- act[[b]]$ls + log(M)
      }
    }
    sp <- c(NE + seq_len(NM), NE + NM + 1)
    M <- max(abs(c(glob[sp], Uv)))
    if (M > 0 && is.finite(M)) {
      glob[sp] <<- glob[sp] / M
      if (!is.null(Uv)) Uv <<- Uv / M
      for (b in names(act)) {
        if (act[[b]]$dm) {
          k <- NE + seq_len(NM)
          act[[b]]$v[k] <<- act[[b]]$v[k] / M
        }
      }
      ls_A <<- ls_A + log(M)
    }
  }
  # values by configuration: unobserved factor X and branch values D
  Xvec <- function() {
    x <- numeric(st$N)
    x[st$iE] <- glob[seq_len(NE)]
    x[st$iM] <- glob[NE + seq_len(NM)]
    x
  }
  Dvec <- function(a) {
    x <- numeric(st$N)
    x[st$iE] <- a$v[seq_len(NE)]
    if (a$dm) x[st$iM] <- a$v[NE + seq_len(NM)]
    x
  }
  node <- function(b, t) {
    ch <- br[[b]]$children
    kids <- act[ch]
    if (any(vapply(kids, is.null, NA))) stop("internal: missing child")
    dm <- kids[[1]]$dm
    rates <- rates_at(t)
    X <- Xvec()
    A <- glob[NE + NM + 1]
    Dk <- lapply(kids, Dvec)
    m <- length(ch)
    val <- numeric(st$N)
    if (m == 2 && !isTRUE(control$node_generic)) {
      T2 <- st$node2
      x <- rates[T2$r] * Dk[[1]][T2$o1] * Dk[[2]][T2$o2]
      if (!dm) x[isM[T2$p]] <- 0
      x[T2$needA] <- x[T2$needA] * A
      k <- which(lengths(T2$oth) > 0 & x != 0)
      for (q in k) x[q] <- x[q] * prod(X[T2$oth[[q]]])
      s <- rowsum(x, T2$p)
      val[as.integer(rownames(s))] <- s[, 1]
    } else for (e in st$node_ev) {
      O <- e$outcome
      if (length(O) < m) next
      p <- e$parent
      if (isM[p] && !dm) next
      r <- rates[e$rate]
      if (r == 0) next
      maps <- DA_lik_injections(m, length(O))
      for (q in seq_len(nrow(maps))) {
        pos <- maps[q, ]
        x <- r
        for (h in seq_len(m)) x <- x * Dk[[h]][O[pos[h]]]
        if (x == 0) next
        oth <- O[-pos]
        x <- x * prod(X[oth])
        if (isM[p] && !any(isM[O])) x <- x * A
        val[p] <- val[p] + x
      }
    }
    val <- val / factorial(m)
    v <- c(val[st$iE], if (dm) val[st$iM])
    for (h in ch) act[[h]] <<- NULL
    act[[b]] <<- list(v = v, ls = sum(vapply(kids, function(a) a$ls, 1)),
                      dm = dm)
  }
  colonize <- function(j, t) {
    rb <- names(br)[vapply(br, function(x) x$clade == j && is.na(x$parent),
                           NA)]
    a <- act[[rb]]
    if (is.null(a) || !a$dm) stop("internal: root branch not active")
    rates <- rates_at(t)
    DM <- numeric(st$N)
    DM[st$iM] <- a$v[NE + seq_len(NM)]
    gnew <- glob
    Anew <- 0
    for (i in which(st$model$gam_pos)) {
      Anew <- Anew + rates[DA_lik_rate_index("gam", i, n = n)] * DM[st$col[i]]
    }
    Fnew <- numeric(st$N)
    for (c in st$iM) {
      R <- st$repl[[c]]
      if (is.null(R)) next
      Fnew[c] <- sum(rates[R[, 1]] * DM[R[, 2]])
    }
    gnew[NE + seq_len(NM)] <- Fnew[st$iM]
    gnew[NE + NM + 1] <- Anew
    glob <<- gnew
    ls_A <<- ls_A + a$ls
    act[[rb]] <<- NULL
    Uv <<- NULL
    # the branches of the next older clade carry DM from now on
    if (j > 1) {
      for (b in names(act)) {
        if (br[[b]]$clade == j - 1 && !act[[b]]$dm) {
          act[[b]]$v <<- c(act[[b]]$v, rep(0, NM))
          act[[b]]$dm <<- TRUE
        }
      }
    }
    current <<- j - 1
  }
  submerge <- function(i) {
    S <- st$sub[[i]]
    tp <- list(DA_lik_terms_eval(S$glob, 1), DA_lik_terms_eval(S$DE, 1),
               DA_lik_terms_eval(S$full, 1), DA_lik_terms_eval(S$U, 1))
    a <- assemble()
    y <- a$y
    new <- DA_lik_rhs(y, tp, a$inst)
    # configurations with island i take the new values, others keep theirs
    keep <- rep(TRUE, length(y))
    hit <- S$configs
    G <- length(glob)
    keep[c(sl$gE[hit[!isM[hit]]], sl$gF[hit[isM[hit]]]) + 1] <- FALSE
    off <- G
    for (b in names(act)) {
      k <- length(act[[b]]$v)
      loc <- c(sl$lDE[hit[!isM[hit]]],
               if (act[[b]]$dm) sl$lDM[hit[isM[hit]]])
      keep[off + loc + 1] <- FALSE
      off <- off + k
    }
    if (!is.null(Uv)) keep[off + sl$lU[hit[isM[hit]]] + 1] <- FALSE
    y[!keep] <- new[!keep]
    disassemble(y)
  }
  # ---- the integration
  tp_cache <- list(key = NULL)
  templates <- function(t) {
    ep <- paste(DA_lik_island_exists(pars, t), collapse = "")
    if (!identical(tp_cache$key, ep)) {
      r <- rates_at(t)
      tp_cache <<- list(key = ep, tp = list(
        DA_lik_terms_eval(st$tpl$glob, r), DA_lik_terms_eval(st$tpl$DE, r),
        DA_lik_terms_eval(st$tpl$full, r), DA_lik_terms_eval(st$tpl$U, r)))
    }
    tp_cache$tp
  }
  max_dt <- control$max_decay / max(rmax, 1e-10)
  for (k in seq_len(length(times) - 1)) {
    t0 <- times[k]
    t1 <- times[k + 1]
    tp <- templates((t0 + t1) / 2)
    nsub <- max(1, ceiling((t1 - t0) / max_dt))
    grid <- seq(t0, t1, length.out = nsub + 1)
    for (s in seq_len(nsub)) {
      a <- assemble()
      y <- DA_lik_integrate(a$y, grid[s], grid[s + 1], tp, a$inst, control)
      disassemble(y)
      rescale()
    }
    # events at t1: submergence, nodes (deepest first), colonization
    for (i in which(!is.na(sub_t) & abs(sub_t - t1) < 1e-12)) submerge(i)
    nodes_here <- names(node_t)[!is.na(node_t) & abs(node_t - t1) < 1e-12]
    while (length(nodes_here) > 0) {
      ready <- nodes_here[vapply(nodes_here, function(b) {
        all(br[[b]]$children %in% names(act))
      }, NA)]
      if (length(ready) == 0) stop("internal: nodes cannot be resolved")
      for (b in ready) node(b, t1)
      nodes_here <- setdiff(nodes_here, ready)
    }
    for (j in rev(which(abs(col_t - t1) < 1e-12))) colonize(j, t1)
    # tips that start at t1 (none: all tips have age 0)
    rescale()
  }
  if (length(act) > 0) stop("internal: branches left at the island age")
  A <- glob[NE + NM + 1]
  if (!(A > 0)) return(-Inf)
  as.numeric(log(A) + ls_A)
}

# all injective maps of m daughters into k outcome positions (rows)
DA_lik_injections <- local({
  cache <- list()
  function(m, k) {
    key <- paste(m, k)
    if (!is.null(cache[[key]])) return(cache[[key]])
    rec <- function(m, avail) {
      if (m == 0) return(matrix(integer(0), 1, 0))
      out <- NULL
      for (a in avail) {
        rest <- rec(m - 1, setdiff(avail, a))
        out <- rbind(out, cbind(a, rest))
      }
      out
    }
    res <- rec(m, seq_len(k))
    dimnames(res) <- NULL
    cache[[key]] <<- res
    res
  }
})
