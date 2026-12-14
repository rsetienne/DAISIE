#' Log-likelihood of the DAISIE_A model
#'
#' @description Computes the exact log-likelihood of an archipelago datalist
#'   (see \code{\link{DAISIE_A_sim_to_datalist}()}) under the DAISIE_A model
#'   (version 10, divergence states; not protracted) in the two cases in which
#'   the lineages of a mainland species evolve independently given their
#'   configurations:
#'   \describe{
#'     \item{\code{"DE"}}{any number of islands without diversity dependence
#'       (\code{K = Inf} on all islands): D-E equations over the lineage
#'       configurations (range and divergence states of the tracked pairs;
#'       \code{\link{DAISIE_A_loglik_size}()} counts them), backward in time
#'       along the phylogenies, with the mainland species (the only
#'       non-endemic lineage) followed across its successive colonizations.}
#'     \item{\code{"Q"}}{one island with any carrying capacity: the
#'       Q-approach of DAISIE (forward in time), with the numbers of
#'       unobserved species and the state of the non-endemic species.}
#'   }
#'   For one island, \code{k = 1} and \code{clado_single = "split"} both are
#'   the likelihood of DAISIE with anagenesis rate \code{alpha} (with
#'   \code{create_CS_version(dd_recolonization = FALSE)}; for finite
#'   \code{K} the Q-approach, with ddmodel 11). Several islands with a finite
#'   carrying capacity have no exact likelihood that can be computed (the
#'   species of a clade share the carrying capacity of each island, so their
#'   states cannot be followed separately); use the neural-network estimator
#'   \code{\link{DAISIE_A_NN}()} for those.
#'
#' @details
#'   \strong{Data.} All clades of a mainland species are treated together:
#'   there is at most one non-endemic species per mainland species, and only
#'   the youngest clade can contain it. A clade that consists of one
#'   non-endemic species can have an unknown colonization time (\code{NA}, as
#'   \code{stac = 1} in DAISIE); it is then the youngest clade and its
#'   colonization time is integrated out. The node table of a clade gives
#'   the phylogeny (a node with more than two daughters is allowed for
#'   method \code{"DE"}, for the splits of widespread lineages into several
#'   species). The likelihood is that of the phylogeny with its daughters in
#'   the given order (each event that gives two lineages contributes its rate
#'   times the average over the two ways of assigning them to the daughters),
#'   as in DAISIE.
#'
#'   \strong{Missing species.} With method \code{"Q"}, exactly the given
#'   number of endemic species of a mainland species is missing (as in
#'   DAISIE). With method \code{"DE"}, each endemic species is sampled with a
#'   probability per range, the fraction of the species with that range that
#'   is in the phylogenies (one fraction for all ranges if a range of a
#'   missing species is unknown); this is the \code{sampling = "rho"} option
#'   of DAISIE_DE.
#'
#'   \strong{Computational limits.} Method \code{"DE"} needs
#'   \eqn{2 \times} (endemic configurations \eqn{+} non-endemic
#'   configurations) \eqn{+ 1} equations, plus the number of configurations
#'   for every branch of the phylogeny that is integrated at the same time.
#'   This grows quickly with the number of islands, their connectivity and
#'   \code{k}: two islands 19, 57 and 131 equations for \code{k} = 1, 2, 3;
#'   three islands on a line 67, 479 and 2023; three fully connected islands
#'   127, 1439 and 8143; four islands on a line 241, 4161 and 31929; four
#'   fully connected islands 1945 for \code{k = 1} and more than
#'   \eqn{10^5} for \code{k = 2} (\code{\link{DAISIE_A_loglik_size}()}).
#'   As a guide, a dataset of a few hundred species takes seconds for three
#'   islands with \code{k = 1} and tens of seconds or more for four islands
#'   on a line with \code{k = 2}. A warning is given above
#'   \code{warn_equations} equations, and the computation is refused above
#'   \code{max_equations} (raise it to try anyway). Method \code{"Q"} needs
#'   \eqn{(\lceil K\rceil + 1)} times (\eqn{1 + 2k +} \code{k} times the
#'   number of branches of a clade) equations; a warning is given above
#'   \code{warn_equations} times 100 and the computation is refused above
#'   \code{max_equations} times 100.
#'
#'   The emergence of islands (\code{island_ages}) and their submergence
#'   (\code{submergence_ages}) are part of both methods.
#'
#' @param pars A \code{DAISIE_A_pars} object
#'   (\code{\link{DAISIE_A_create_pars}()}); \code{beta} is not used.
#' @param datalist Archipelago datalist (\code{\link{DAISIE_A_sim_to_datalist}()},
#'   \code{\link{DAISIE_A_phylo_to_clade}()}).
#' @param method \code{"auto"} (default: \code{"DE"} if all \code{K} are
#'   infinite, otherwise \code{"Q"} for one island), \code{"DE"} or
#'   \code{"Q"}.
#' @param cond Conditioning: 0 (default) none; 1 on at least one species on
#'   the archipelago.
#' @param warn_equations,max_equations Number of equations above which a
#'   warning is given, and above which the computation is refused (see
#'   Details).
#' @param control List of settings: \code{atol}, \code{rtol} (tolerances of
#'   the integration, default \code{1e-12} and \code{1e-8}), \code{method}
#'   (integration method: \code{"dopri5"} (default), \code{"cash_karp54"} or
#'   \code{"fehlberg78"}), \code{max_steps}, \code{res} (method \code{"Q"}
#'   with \code{K = Inf}: largest number of unobserved species, default
#'   100).
#' @param cores Number of processes over which the mainland species are
#'   divided (their likelihoods are independent; forked processes, not on
#'   Windows).
#' @param verbose Logical; print the log-likelihood per mainland species.
#'
#' @return The log-likelihood, with attributes \code{method} and
#'   \code{equations} (the number of equations of the configurations for
#'   method \code{"DE"}).
#' @family DAISIE_A
#' @export
#' @examples
#' pars <- DAISIE_A_create_pars(n_islands = 2, lac = 1, mu = 0.5, gam = 0.05,
#'                              alpha = 1, k = 1, disp = 0.5)
#' set.seed(2)
#' sims <- DAISIE_A_sim(time = 2, M = 20, pars = pars, replicates = 1,
#'                      verbose = FALSE)
#' datalist <- DAISIE_A_sim_to_datalist(sims[[1]])
#' DAISIE_A_loglik(pars, datalist)
DAISIE_A_loglik <- function(pars,
                            datalist,
                            method = "auto",
                            cond = 0,
                            warn_equations = 2000,
                            max_equations = 20000,
                            control = list(),
                            cores = 1,
                            verbose = FALSE) {
  if (!DAISIE_A_are_pars(pars)) {
    stop("'pars' must be created with DAISIE_A_create_pars().")
  }
  method <- DA_lik_method(pars, method)
  first <- datalist[[1]]
  if (is.null(first$island_age) || is.null(first$not_present)) {
    stop("The first element of 'datalist' must have 'island_age' and ",
         "'not_present'.")
  }
  if (!is.null(first$n_islands) && first$n_islands != pars$n_islands) {
    stop("The datalist has ", first$n_islands, " islands and 'pars' ",
         pars$n_islands, ".")
  }
  if (!cond %in% c(0, 1)) stop("'cond' must be 0 or 1.")
  T <- first$island_age
  entries <- datalist[-1]
  if (method == "DE") {
    st <- DA_lik_structure_cached(pars, warn_equations, max_equations)
    neq <- 2 * st$N + 1
    fun <- function(entry) DA_lik_DE_species(entry, pars, st, T, control)
  } else {
    neq <- DA_lik_Q_size(pars, entries, control)
    if (neq > 100 * max_equations) {
      stop("The likelihood needs about ", format(neq, big.mark = ","),
           " equations, which is not feasible (raise 'max_equations' to ",
           "try anyway).")
    }
    if (neq > 100 * warn_equations) {
      warning("The likelihood needs about ", format(neq, big.mark = ","),
              " equations; it can be slow.")
    }
    fun <- function(entry) DA_lik_Q_species(entry, pars, T, control)
  }
  if (cores > 1 && .Platform$OS.type == "unix" && length(entries) > 1) {
    ls <- unlist(parallel::mclapply(entries, fun, mc.cores = cores))
  } else {
    ls <- numeric(length(entries))
    for (q in seq_along(entries)) {
      ls[q] <- fun(entries[[q]])
      if (ls[q] == -Inf) break
    }
  }
  if (verbose) {
    for (q in seq_along(ls)) message("Mainland species ", q, ": ", ls[q])
  }
  out <- sum(ls)
  M <- first$not_present + length(entries)
  if (first$not_present > 0 || cond == 1) {
    l0 <- fun(NULL)
    out <- out + first$not_present * l0
    if (cond == 1) {
      p_none <- exp(M * l0)
      out <- out - log1p(-p_none)
    }
  }
  structure(out, method = method, equations = neq)
}

DA_lik_method <- function(pars, method) {
  method <- match.arg(method, c("auto", "DE", "Q"))
  noK <- all(is.infinite(pars$K))
  if (method == "auto") {
    if (noK) return("DE")
    if (pars$n_islands == 1) return("Q")
    stop("There is no exact likelihood for several islands with a finite ",
         "carrying capacity K: the species of a clade share the carrying ",
         "capacity of each island. Use DAISIE_A_NN() for this model, or ",
         "K = Inf.")
  }
  if (method == "DE" && !noK) {
    stop("Method \"DE\" requires K = Inf on all islands.")
  }
  if (method == "Q" && pars$n_islands != 1) {
    stop("Method \"Q\" is for one island.")
  }
  method
}

# number of equations of the Q-approach (for the largest clade)
DA_lik_Q_size <- function(pars, entries, control) {
  res <- if (is.null(control$res)) 100 else control$res
  nmax <- if (is.finite(pars$K)) ceiling(pars$K) else
    res + max(c(0, vapply(entries, function(x) length(x$missing), 1)))
  nb <- max(c(1, unlist(lapply(entries, function(x) {
    vapply(x$clades, function(cl) nrow(cl$nodes), 1)
  }))))
  (nmax + 1) * (1 + 2 * pars$k + pars$k * nb)
}

# the structure of the D-E likelihood, built once per archipelago layout
DA_lik_cache <- new.env()

DA_lik_structure_cached <- function(pars, warn_equations, max_equations) {
  m <- DA_lik_model(pars)
  key <- digest::digest(list(m$n, m$adj, m$k, m$split_single, m$gam_pos,
                             m$D_pos))
  st <- DA_lik_cache[[key]]
  if (is.null(st)) {
    max_configs <- floor((max_equations - 1) / 2)
    st <- tryCatch(DA_lik_DE_structure(m, max_configs),
                   DA_lik_too_large = function(e) NULL)
    if (is.null(st)) {
      stop("The likelihood of this archipelago needs more than ",
           format(max_equations, big.mark = ","), " equations (",
           m$n, " islands, k = ", m$k, "), which is not feasible. ",
           "Use fewer islands, a sparser connectivity or a smaller k, or ",
           "DAISIE_A_NN(); raise 'max_equations' to try anyway.",
           call. = FALSE)
    }
    assign(key, st, envir = DA_lik_cache)
  }
  neq <- 2 * st$N + 1
  if (neq > warn_equations) {
    warning("The likelihood of this archipelago needs ",
            format(neq, big.mark = ","), " equations (and ",
            format(st$N, big.mark = ","), " more per branch of the ",
            "phylogeny); it can be slow.", call. = FALSE)
  }
  st
}

#' Maximum-likelihood estimation for DAISIE_A
#'
#' @description Maximizes \code{\link{DAISIE_A_loglik}()} over the rates
#'   named in \code{estimate}; the other rates and all settings (layout,
#'   \code{k}, \code{clado_single}, island ages) are those of \code{pars}.
#'   An estimated rate is the same on all islands on which it is positive in
#'   \code{pars} (islands with a zero rate keep it); \code{disp} multiplies
#'   the connectivity matrix of \code{pars}.
#'
#' @param datalist Archipelago datalist.
#' @param pars A \code{DAISIE_A_pars} object: the fixed rates and settings,
#'   and the initial values of the estimated rates (unless \code{init} is
#'   given).
#' @param estimate Names of the rates to estimate, from \code{"lac"},
#'   \code{"mu"}, \code{"K"} (only for one island), \code{"gam"},
#'   \code{"alpha"} and \code{"disp"}.
#' @param init Optional initial values of the estimated rates (named or in
#'   the order of \code{estimate}).
#' @param optimmethod,optimpars,num_cycles Settings of
#'   \code{\link[DDD]{optimizer}()}: method (\code{"subplex"} (default) or
#'   \code{"simplex"}), tolerances and maximum number of iterations, and
#'   number of cycles.
#' @inheritParams DAISIE_ML_output_doc
#' @inheritParams DAISIE_A_loglik
#' @return A data frame with the estimates, the maximum log-likelihood
#'   (\code{loglik}), the number of estimated rates (\code{df}) and the
#'   convergence code of the optimizer (\code{conv}, 0 is success).
#' @family DAISIE_A
#' @export
DAISIE_A_ML <- function(datalist,
                        pars,
                        estimate = c("lac", "mu", "gam", "alpha", "disp"),
                        init = NULL,
                        method = "auto",
                        cond = 0,
                        optimmethod = "subplex",
                        optimpars = c(1e-4, 1e-4, 1e-6, 1000),
                        num_cycles = 1,
                        warn_equations = 2000,
                        max_equations = 20000,
                        control = list(),
                        cores = 1,
                        verbose = 0) {
  verbose <- DAISIE_verbose_level(verbose)
  if (!DAISIE_A_are_pars(pars)) {
    stop("'pars' must be created with DAISIE_A_create_pars().")
  }
  all_rates <- c("lac", "mu", "K", "gam", "alpha", "disp")
  if (length(estimate) == 0 || !all(estimate %in% all_rates) ||
      anyDuplicated(estimate)) {
    stop("'estimate' must contain names from ",
         paste(all_rates, collapse = ", "), ".")
  }
  if ("K" %in% estimate && pars$n_islands > 1) {
    stop("K can only be estimated for one island.")
  }
  if (is.null(init)) {
    init <- vapply(estimate, function(nm) {
      x <- if (nm == "disp") pars$disp else pars[[nm]]
      mean(x[x > 0])
    }, 1)
  }
  if (!is.null(names(init))) init <- init[estimate]
  if (length(init) != length(estimate) || any(!is.finite(init)) ||
      any(init <= 0)) {
    stop("'init' must have a positive finite value per estimated rate.")
  }
  # the structure is built (and checked) once
  method <- DA_lik_method(DA_lik_update_pars(pars, init, estimate), method)
  if (method == "DE") {
    DA_lik_structure_cached(pars, warn_equations, max_equations)
  }
  fun <- function(trparsopt) {
    if (any(trparsopt < 0 | trparsopt >= 1)) return(-Inf)
    x <- trparsopt / (1 - trparsopt)
    p <- DA_lik_update_pars(pars, x, estimate)
    l <- DAISIE_loglik_for_optimizer(suppressWarnings(DAISIE_A_loglik(
      p, datalist, method = method, cond = cond,
      warn_equations = Inf, max_equations = max_equations,
      control = control, cores = cores)), verbose = verbose)
    l <- as.numeric(l)
    if (is.na(l)) {
      DAISIE_ml_problem("nan", verbose = verbose)
      l <- -Inf
    }
    l
  }
  DAISIE_verbose_message(
    verbose, 0,
    "You are optimizing: ", paste(estimate, collapse = " "), "\n",
    "You are fixing: the other rates and settings of pars"
  )
  DAISIE_ml_problems_reset()
  tr <- init / (1 + init)
  l0 <- fun(tr)
  print_init_ll(initloglik = l0, verbose = verbose)
  if (!is.finite(l0)) {
    stop("The log-likelihood at the initial values is not finite.")
  }
  # the iterations of the optimizer are printed at verbose >= 1 (the fifth
  # element of optimpars of DDD::optimizer())
  optimpars <- c(optimpars[1:4], DAISIE_ddd_verbose(verbose))
  out <- DDD::optimizer(optimmethod = optimmethod, optimpars = optimpars,
                        fun = DAISIE_ml_trace(fun, parnames = estimate,
                                              verbose = verbose,
                                              optimmethod = optimmethod),
                        trparsopt = tr, num_cycles = num_cycles)
  DAISIE_ml_problems_report(verbose)
  est <- out$par / (1 - out$par)
  res <- as.data.frame(as.list(stats::setNames(as.numeric(est), estimate)))
  res$loglik <- as.numeric(out$fvalues)
  res$df <- length(estimate)
  res$conv <- as.numeric(out$conv)
  DAISIE_ml_print_estimates(parnames = estimate, pars = as.numeric(est),
                            loglik = res$loglik, verbose = verbose)
  res
}

# pars with new values of shared rates
DA_lik_update_pars <- function(pars, values, names) {
  n <- pars$n_islands
  for (q in seq_along(names)) {
    v <- values[q]
    nm <- names[q]
    if (nm == "disp") {
      pars$disp <- v
      pars$D <- v * pars$C
    } else if (nm == "alpha") {
      pars$alpha <- v
    } else {
      # islands where the rate is zero in 'pars' keep it zero (e.g. islands
      # that cannot be colonized from the mainland)
      pars[[nm]] <- ifelse(pars[[nm]] > 0, v, 0)
    }
  }
  pars
}
