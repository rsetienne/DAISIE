# Evaluation of the clade likelihoods, serially or in parallel on persistent
# workers.
#
# The likelihood of an island (or of several islands in DAISIE_MW_ML and
# DAISIE_ML2) is a sum over independent terms: the probability that a
# mainland lineage has no descendants on the island (one term per island and
# type) and the likelihood of each colonist lineage (clade). These terms are
# described as "units" (a function and its arguments), which are evaluated by
# DAISIE_eval_units(). Identical clades give a single unit.
#
# Starting worker processes takes a few seconds (each worker has to load
# DAISIE and its dependencies), so the workers are started once per maximum
# likelihood optimization (DAISIE_parallel_begin() / DAISIE_parallel_end())
# or once by the user (DAISIE_parallel_start() / DAISIE_parallel_stop()), and
# kept alive between likelihood evaluations. The evaluation time of every
# unit is recorded, and the units are distributed over the workers with the
# slowest units first.

.DAISIE_parallel <- new.env(parent = emptyenv())

#' @title Start or stop persistent worker processes for likelihood
#' computations
#' @description \code{DAISIE_parallel_start()} starts worker processes that
#' compute the likelihoods of the colonist lineages (clades) in parallel, and
#' keeps them alive until \code{DAISIE_parallel_stop()} is called. All
#' subsequent calls of \code{\link{DAISIE_loglik_CS}},
#' \code{\link{DAISIE_DE_loglik_CS}}, \code{\link{DAISIE_SR_loglik_CS}},
#' \code{\link{DAISIE_ML}} and \code{\link{DAISIE_MW_ML}} use these workers.
#' This is useful when many likelihoods are computed outside a single maximum
#' likelihood optimization (which starts and stops its own workers), for
#' example for profile likelihoods. The workers load the same version of
#' DAISIE as the calling session.
#' @param cpus Number of worker processes, at most the number of available
#' cores (see \code{\link{DAISIE_available_cores}}), which is also the
#' default (\code{NULL}).
#' @return \code{DAISIE_parallel_start()} returns the cluster of workers
#' invisibly, \code{DAISIE_parallel_stop()} returns \code{NULL} invisibly.
#' @author Rampal S. Etienne
#' @examples
#' \dontrun{
#' data(Galapagos_datalist)
#' DAISIE_parallel_start(cpus = 2)
#' loglik <- DAISIE_loglik_all(
#'   pars1 = c(2.55, 2.68, Inf, 0.0093, 1.01),
#'   pars2 = c(100, 0, 0, 0),
#'   datalist = Galapagos_datalist)
#' DAISIE_parallel_stop()
#' }
#' @export DAISIE_parallel_start
DAISIE_parallel_start <- function(cpus = NULL) {
  DAISIE_parallel_stop()
  cpus <- DAISIE_resolve_cpus(cpus)
  cl <- DAISIE_make_cluster(cpus)
  .DAISIE_parallel$cl <- cl
  .DAISIE_parallel$owner <- "user"
  .DAISIE_parallel$mode <- "local"
  .DAISIE_parallel$cpus <- cpus
  .DAISIE_parallel$cost <- new.env(parent = emptyenv())
  .DAISIE_parallel$failed <- FALSE
  invisible(cl)
}

#' @rdname DAISIE_parallel_start
#' @export DAISIE_parallel_stop
DAISIE_parallel_stop <- function() {
  if (!is.null(.DAISIE_parallel$cl)) {
    try(parallel::stopCluster(.DAISIE_parallel$cl), silent = TRUE)
  }
  rm(list = ls(.DAISIE_parallel, all.names = TRUE), envir = .DAISIE_parallel)
  invisible(NULL)
}

#' @title Number of cores available for parallel computations
#' @description Returns the number of cores that DAISIE uses by default for
#' parallel computations. This is the value of the option
#' \code{DAISIE.cpus} if it is set, otherwise
#' \code{parallelly::availableCores()} if the parallelly package is installed
#' (which takes into account the cores allocated by job schedulers such as
#' Slurm, and the limit of 2 cores in R CMD check), and otherwise
#' \code{parallel::detectCores()} (at most 2 when the environment variable
#' \code{_R_CHECK_LIMIT_CORES_} is set).
#' @return integer
#' @author Rampal S. Etienne
#' @export DAISIE_available_cores
DAISIE_available_cores <- function() {
  n <- getOption("DAISIE.cpus")
  if (is.null(n)) {
    if (requireNamespace("parallelly", quietly = TRUE)) {
      n <- parallelly::availableCores()
    } else {
      n <- parallel::detectCores()
      if (is.na(n)) n <- 1
      if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) n <- min(n, 2)
    }
  }
  return(max(1L, as.integer(n)))
}

# More workers than cores only slows the computation down
DAISIE_resolve_cpus <- function(cpus) {
  available <- DAISIE_available_cores()
  if (is.null(cpus) || length(cpus) == 0 || is.na(cpus)) {
    return(available)
  }
  return(max(1L, min(as.integer(cpus), available)))
}

# Starts the worker processes and loads DAISIE in each of them: the installed
# version that the calling session uses, or, if the calling session loaded
# DAISIE with pkgload::load_all(), the same source package.
DAISIE_make_cluster <- function(cpus) {
  # TCP_NODELAY on the sockets: without it, every message of more than a few
  # kilobytes to a worker is delayed by about 40 ms (Nagle's algorithm and
  # delayed acknowledgements), which is longer than many clade likelihoods
  # take to compute
  old_options <- options(socketOptions = "no-delay")
  cl <- tryCatch(parallel::makePSOCKcluster(cpus),
                 finally = options(old_options))
  ok <- FALSE
  on.exit(if (!ok) try(parallel::stopCluster(cl), silent = TRUE))
  ns <- asNamespace("DAISIE")
  path <- getNamespaceInfo(ns, "path")
  dev <- exists(".__DEVTOOLS__", envir = ns, inherits = FALSE) &&
    requireNamespace("pkgload", quietly = TRUE)
  # The library from which this session loaded DAISIE comes first, so that
  # the workers load the same copy, also when it was loaded with
  # library(DAISIE, lib.loc = ...) from a library that is not in .libPaths().
  # .libPaths() keeps its value in its own environment, so it is called by
  # name on the workers (a copy of the function would not change it).
  lib_paths <- .libPaths()
  if (!dev) {
    lib_paths <- unique(c(dirname(path), lib_paths))
  }
  parallel::clusterCall(cl, base::do.call, ".libPaths", list(lib_paths))
  if (dev) {
    parallel::clusterCall(cl, pkgload::load_all, path,
                          compile = FALSE, quiet = TRUE)
  } else {
    parallel::clusterCall(cl, base::loadNamespace, "DAISIE")
  }
  worker_paths <- unlist(parallel::clusterCall(cl, base::getNamespaceInfo,
                                               "DAISIE", "path"))
  same <- normalizePath(worker_paths, mustWork = FALSE) ==
    normalizePath(path, mustWork = FALSE)
  if (!all(same)) {
    stop("The worker processes loaded DAISIE from ",
         paste(unique(worker_paths[!same]), collapse = ", "),
         " instead of ", path, ".")
  }
  ok <- TRUE
  return(cl)
}

# Called by the maximum likelihood functions before the optimization. Returns
# the previous state, to be passed to DAISIE_parallel_end().
DAISIE_parallel_begin <- function(parallel = "auto", cpus = NULL) {
  parallel <- match.arg(parallel, c("auto", "no", "local", "cluster", "yes"))
  if (parallel %in% c("cluster", "yes")) parallel <- "local"
  old <- as.list(.DAISIE_parallel, all.names = TRUE)
  if (identical(.DAISIE_parallel$owner, "user") &&
      !is.null(.DAISIE_parallel$cl)) {
    # workers started by the user are kept, unless parallel = "no"
    .DAISIE_parallel$suspended <- (parallel == "no")
    return(old)
  }
  .DAISIE_parallel$cl <- NULL
  .DAISIE_parallel$owner <- "ML"
  .DAISIE_parallel$mode <- parallel
  .DAISIE_parallel$cpus <- if (parallel == "no") 1L else DAISIE_resolve_cpus(cpus)
  .DAISIE_parallel$cost <- new.env(parent = emptyenv())
  .DAISIE_parallel$failed <- FALSE
  .DAISIE_parallel$suspended <- FALSE
  return(old)
}

# Called by the maximum likelihood functions after the optimization (also
# after an error): stops the workers started by DAISIE_parallel_begin() and
# restores the previous state.
DAISIE_parallel_end <- function(old) {
  if (identical(.DAISIE_parallel$owner, "ML") &&
      !is.null(.DAISIE_parallel$cl) &&
      !identical(.DAISIE_parallel$cl, old$cl)) {
    try(parallel::stopCluster(.DAISIE_parallel$cl), silent = TRUE)
  }
  rm(list = ls(.DAISIE_parallel, all.names = TRUE), envir = .DAISIE_parallel)
  for (name in names(old)) {
    assign(name, old[[name]], envir = .DAISIE_parallel)
  }
  invisible(NULL)
}

# Key that identifies a clade by the fields that its likelihood depends on.
# Two clades with the same key have the same likelihood.
DAISIE_clade_key <- function(clade, fields) {
  values <- lapply(fields, function(field) {
    value <- clade[[field]]
    if (is.numeric(value)) as.numeric(value) else value
  })
  return(digest::digest(values, algo = "xxhash64"))
}

# For each element of keys, the index of its first occurrence
DAISIE_first_occurrence <- function(keys) {
  return(match(keys, keys))
}

# Rough guess of the relative computation time of a unit, used before its
# evaluation time has been measured
DAISIE_unit_cost_guess <- function(unit) {
  args <- unit$args
  size <- length(args$brts) + sum(args$missnumspec)
  max_age <- isTRUE(any(args$stac %in% c(1, 5, 6, 7, 8, 9)))
  return(1e-4 * (size + 1) * (1 + 9 * max_age))
}

# Distributes the units over chunks such that the chunks have similar total
# cost (longest processing time first), and returns the chunks ordered from
# the most to the least costly, so that the slowest units are started first.
DAISIE_make_chunks <- function(cost, n_workers) {
  n_chunks <- min(length(cost), 3 * n_workers)
  load <- numeric(n_chunks)
  members <- vector("list", n_chunks)
  for (i in order(cost, decreasing = TRUE)) {
    k <- which.min(load)
    members[[k]] <- c(members[[k]], i)
    load[k] <- load[k] + cost[i]
  }
  return(members[order(load, decreasing = TRUE)])
}

DAISIE_eval_unit <- function(unit) {
  fun <- switch(unit$fun,
                CS = DAISIE_loglik_CS_choice,
                DE = DAISIE_DE_loglik,
                SR = DAISIE_loglik_CS_shift,
                stop("Unknown type of likelihood unit: ", unit$fun))
  return(do.call(fun, unit$args))
}

# Function that the workers run on a chunk of units; max_steps is the limit
# on the number of steps of the C++ solvers in the main process (see
# DAISIE_CS_max_steps()), which the workers use as well
DAISIE_parallel_worker <- function(units, max_steps = NULL) {
  if (!is.null(max_steps)) {
    DAISIE_CS_max_steps(max_steps)
  }
  n <- length(units)
  loglik <- numeric(n)
  time <- numeric(n)
  for (j in seq_len(n)) {
    t0 <- proc.time()[["elapsed"]]
    # An error in the likelihood of a unit (e.g. a failed integration) is
    # returned to the main process, which raises it there; the workers
    # themselves are fine and stay in use
    lj <- tryCatch(DAISIE_eval_unit(units[[j]]), error = function(e) e)
    if (inherits(lj, "error")) {
      return(list(loglik = loglik, time = time,
                  error = conditionMessage(lj)))
    }
    loglik[j] <- lj
    time[j] <- proc.time()[["elapsed"]] - t0
  }
  return(list(loglik = loglik, time = time))
}

DAISIE_eval_units_serial <- function(units, progress = FALSE) {
  n <- length(units)
  out <- rep(NA_real_, n)
  time <- rep(NA_real_, n)
  if (progress && n > 0) {
    pb <- utils::txtProgressBar(min = 0, max = n, style = 3)
    on.exit(close(pb))
  }
  for (j in seq_len(n)) {
    t0 <- proc.time()[["elapsed"]]
    out[j] <- DAISIE_eval_unit(units[[j]])
    time[j] <- proc.time()[["elapsed"]] - t0
    if (progress) utils::setTxtProgressBar(pb, j)
    # the likelihood is zero, so the other units are not needed
    if (isTRUE(units[[j]]$stop_if_minus_inf) && identical(out[j], -Inf)) {
      break
    }
  }
  return(list(loglik = out, time = time))
}

DAISIE_store_unit_times <- function(units, time) {
  cost <- .DAISIE_parallel$cost
  if (is.null(cost)) return(invisible(NULL))
  for (j in seq_along(units)) {
    if (!is.na(time[j]) && !is.null(units[[j]]$key)) {
      assign(units[[j]]$key, time[j], envir = cost)
    }
  }
  invisible(NULL)
}

DAISIE_parallel_failed <- function(e) {
  warning("Parallel computation of the likelihood failed (",
          conditionMessage(e), "); continuing without parallel computation.",
          call. = FALSE)
  if (identical(.DAISIE_parallel$owner, "ML") &&
      !is.null(.DAISIE_parallel$cl)) {
    try(parallel::stopCluster(.DAISIE_parallel$cl), silent = TRUE)
    .DAISIE_parallel$cl <- NULL
  }
  .DAISIE_parallel$failed <- TRUE
  invisible(NULL)
}

# Evaluates a list of units and returns their log likelihoods. Each unit is a
# list with elements fun ("CS", "DE" or "SR"), args (the arguments of the
# likelihood function), key (identifies the unit for the bookkeeping of its
# evaluation time) and stop_if_minus_inf (if TRUE and the unit has
# loglikelihood -Inf, the remaining units are not needed and may be returned
# as NA).
DAISIE_eval_units <- function(units, progress = FALSE) {
  ctx <- .DAISIE_parallel
  n <- length(units)
  use_parallel <- n >= 2 &&
    !is.null(ctx$mode) && ctx$mode != "no" &&
    !isTRUE(ctx$failed) && !isTRUE(ctx$suspended) &&
    (!is.null(ctx$cl) || isTRUE(ctx$cpus >= 2))
  if (!use_parallel) {
    res <- DAISIE_eval_units_serial(units, progress = progress)
    DAISIE_store_unit_times(units, res$time)
    return(res$loglik)
  }
  if (is.null(ctx$cl)) {
    if (ctx$mode == "auto") {
      # Parallel computation pays off only if a likelihood evaluation takes
      # a while; decide after a serial evaluation
      res <- DAISIE_eval_units_serial(units, progress = progress)
      DAISIE_store_unit_times(units, res$time)
      if (sum(res$time, na.rm = TRUE) >
          getOption("DAISIE.parallel_threshold", 0.5)) {
        tryCatch(ctx$cl <- DAISIE_make_cluster(ctx$cpus),
                 error = DAISIE_parallel_failed)
      }
      return(res$loglik)
    }
    cl <- tryCatch(DAISIE_make_cluster(ctx$cpus),
                   error = function(e) {
                     DAISIE_parallel_failed(e)
                     NULL
                   })
    if (is.null(cl)) {
      return(DAISIE_eval_units_serial(units, progress = progress)$loglik)
    }
    ctx$cl <- cl
  }
  cost <- vapply(units, function(unit) {
    measured <- if (is.null(unit$key)) NULL else ctx$cost[[unit$key]]
    if (is.null(measured)) {
      DAISIE_unit_cost_guess(unit)
    } else {
      measured + 1e-4
    }
  }, numeric(1))
  chunks <- DAISIE_make_chunks(cost, length(ctx$cl))
  res <- tryCatch(
    parallel::clusterApplyLB(ctx$cl,
                             lapply(chunks, function(idx) units[idx]),
                             DAISIE_parallel_worker,
                             max_steps = DAISIE_CS_max_steps()),
    error = function(e) {
      DAISIE_parallel_failed(e)
      NULL
    })
  if (is.null(res)) {
    # this also reproduces genuine errors in the likelihood computation
    res <- DAISIE_eval_units_serial(units, progress = progress)
    return(res$loglik)
  }
  unit_error <- unlist(lapply(res, function(r) r$error))
  if (length(unit_error) > 0) {
    stop(unit_error[1], call. = FALSE)
  }
  out <- numeric(n)
  time <- numeric(n)
  for (k in seq_along(chunks)) {
    out[chunks[[k]]] <- res[[k]]$loglik
    time[chunks[[k]]] <- res[[k]]$time
  }
  DAISIE_store_unit_times(units, time)
  return(out)
}
