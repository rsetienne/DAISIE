#' Maximum Likelihood Estimation for the DAISIE Trait Model
#'
#' @inheritParams DAISIE_ML_output_doc
#' @inheritParams default_params_doc
#' @description
#' This function estimates the maximum likelihood (ML) for a given dataset
#' using a trait-dependent model. The model includes parameters for
#' cladogenesis, extinction, colonization, anagenesis, and state transitions.
#' The optimization is done using the `TRAISIE_ml` function.
#' @param datalist A list containing the data used for likelihood calculation.
#' @param idparslist A list containing the model parameters required for the
#' trait-dependent diversification process.
#' Each element in the list corresponds to a specific set of parameters:
#'
#' \describe{
#'   \item{\code{idparslist[[1]]}}{
#'     A numeric vector specifying the \strong{cladogenesis rates}
#'     (\eqn{\lambda_c}) for each trait state. Each element in the vector
#'     corresponds to the cladogenesis rate for a different state.
#'   }
#'
#'   \item{\code{idparslist[[2]]}}{
#'     A numeric vector specifying the \strong{extinction rates}
#'     (\eqn{\mu}) for each trait state. Each element in the vector
#'     corresponds to the extinction rate for a different state.
#'   }
#'
#'   \item{\code{idparslist[[3]]}}{
#'     A numeric vector specifying the \strong{immigration rates}
#'     (\eqn{\gamma}) for each trait state. Each element in the vector
#'     corresponds to the immigration rate for a different state.
#'   }
#'
#'   \item{\code{idparslist[[4]]}}{
#'     A numeric vector specifying the \strong{anagenesis rates}
#'     (\eqn{\lambda_a}) for each trait state. Each element in the vector
#'     corresponds to the anagenesis rate for a different state.
#'   }
#'
#'   \item{\code{idparslist[[5]]}}{
#'     A transition matrix describing the transition rates between all
#'     trait states. The matrix is square, and its entries represent
#'     transition rates between states:
#'
#'     \describe{
#'       \item{\code{idparslist[[5]][i, j]}}{
#'         The transition rate from state \eqn{i} to state \eqn{j},
#'         where \eqn{i} and \eqn{j} range from 1 to the total number
#'         of states.
#'       }
#'
#'       \item{Diagonal elements}{
#'         \code{idparslist[[5]][i, i]} represents the self-transition
#'         rate and is equal to 0.
#'       }
#'     }
#'   }
#'
#'   \item{\code{idparslist[[6]]}}{
#'     A fixed value for the parameter \eqn{p}, which specifies the
#'     probability that a trait transition results in a new species.
#'     If \eqn{p = 1}, every transition results in a new species.
#'     If \eqn{p = 0}, the transition does not lead to the creation
#'     of a new species.
#'   }
#' }

#' @param idparsopt A vector of integers specifying which parameters are to be
#' optimized.
#' @param idparsfix A vector of integers specifying which parameters are to be
#' kept fixed.
#' @param parsfix A vector of values corresponding to the fixed parameters
#' specified in `idparsfix`.
#' @param idfactorsopt id of the factors that will be optimized. There are not
#'  fixed factors, so use a constant within `functions_defining_params`.
#' @param initfactors the initial guess for a factor (it should be set to `NULL`
#'  when no factors).
#' @param idparsfuncdefpar id of the parameters which will be a function of
#' optimized and/or fixed parameters. The order of id should match
#' `functions_defining_params`.
#' @param functions_defining_params a list of functions. Each element will be a
#'  function which defines a parameter e.g. `par_3 <- par_1 * factor_1`.
#'  Parameters are written `par_` followed by their id, factors `factor_`
#'  followed by their id. A function can use a parameter defined by an
#'  earlier function in the list, not by a later one.
#'
#' @details
#' This function runs the maximum likelihood estimation for a dataset based on
#' the trait-dependent model. The optimization process uses the
#' `TRAISIE_ml` function to adjust the parameters for the best fit to the
#' data. The function assumes that the dataset is prepared correctly, and the
#' parameter IDs are provided for both optimization and fixing.
#'
#' @returns
#' A list containing the following elements:
#' \describe{
#'   \item{\code{MLpars}}{The optimized parameter values.}
#'   \item{\code{ML}}{The calculated log-likelihood value for the model.}
#'   \item{\code{conv}}{The convergence status of the optimization process.}
#' }
#'
#' @examples
#' \dontrun{
#' ############## Parameter Estimation
#' ### Binary State Model without Hidden States
#'
#' # Define the parameter list for the model
#' idparslist <- list()
#' idparslist[[1]] <- c(1, 1)  # lambda_c
#' idparslist[[2]] <- c(2, 2)  # mu
#' idparslist[[3]] <- c(3, 3)  # gamma
#' idparslist[[4]] <- c(4, 4)  # lambda_a
#'
#' # Transition matrix for the model (since there are two trait states)
#' idparslist[[5]] <- matrix(0, 2, 2)
#' colnames(idparslist[[5]]) <- c("0", "1")
#' rownames(idparslist[[5]]) <- colnames(idparslist[[5]])
#'
#' # transitions matrix
#' idparslist[[5]][1, 2] <- 5  # 0 -> 1
#' idparslist[[5]][2, 1] <- 6  # 1 -> 0
#' idparslist[[5]][1, 1] <- 7  # 0 -> 0
#' idparslist[[5]][2, 2] <- 7  # 1 -> 1
#'
#' # Set matrix pij
#' idparslist[[6]] <- matrix(8, 2, 2)
#'
#' # Parameters to optimize
#' idparsopt <- 1:6
#' idparsopt <- idparsopt[idparsopt > 0]  # We will optimize parameters 1 to 6
#'
#' # Example of starting values for the optimization
#' initvals2 <- c(1.07, 1.0102, 0.0035, 0.174, 1, 1)
#'
#' # Preparing the parameter optimization values
#' initparsopt <- initvals2
#' idparsfix <- c(0, 7, 8) # We will not optimize parameters 1 to 6
#' parsfix <- c(0, 0, 0)  # Fixed parameter, qs and p not to be estimated
#' trparsopt <- initparsopt / (1 + initparsopt)
#' trparsopt[which(initparsopt == Inf)] <- 1
#' trparsfix <- parsfix / (1 + parsfix)
#' trparsfix[which(parsfix == Inf)] <- 1
#'
#' # Run the ML estimation with the provided dataset
#' ml_estimates <- TRAISIE_ml(datalist,
#'                                 num_observed_states = 2,
#'                                 num_hidden_states = 1,
#'                                 idparslist = idparslist,
#'                                 idparsopt = idparsopt,
#'                                 initparsopt = initvals2,
#'                                 idparsfix = idparsfix,
#'                                 parsfix = parsfix,
#'                                 atol = 1e-15,
#'                                 rtol = 1e-15,
#'                                 num_threads = 8,
#'                                 verbose = TRUE)
#'
#' # View the results
#' print(ml_estimates)
#' }
#'
#'
#' @export
TRAISIE_ml <- function(datalist,
                            num_observed_states,
                            num_hidden_states,
                            idparslist,
                            idparsopt,
                            initparsopt,
                            idparsfix,
                            parsfix,
                            cond = 1,
                            tol = c(1e-04, 1e-05, 1e-07),
                            maxiter = 2000 * round((1.25) ^ length(idparsopt)),
                            optimmethod = "simplex",
                            methode = "odeint::runge_kutta_cash_karp54",
                            num_cycles = 1,
                            verbose = 0,
                            num_threads = 1,
                             atol = 1e-15,
                             rtol = 1e-15,
                             sampling = "rho",
                             n_integration = "power_series",
                             idfactorsopt = NULL,
                             initfactors = NULL,
                             idparsfuncdefpar = NULL,
                             functions_defining_params = NULL
) {

  sampling <- match.arg(sampling, c("rho", "n"))
  verbose <- DAISIE_verbose_level(verbose)

  structure_func <- NULL
  if (!is.null(functions_defining_params)) {
    structure_func <- set_and_check_structure_func(idparsfuncdefpar,
                                                   functions_defining_params,
                                                   idparslist,
                                                   idparsopt,
                                                   idfactorsopt,
                                                   idparsfix,
                                                   initfactors)
  } else {
    if (identical(as.numeric(sort(c(idparsopt, idparsfix))),
                  as.numeric(sort(unique(unlist(idparslist))))) == FALSE) {
      stop("All elements in idparslist must be included in either
               idparsopt or idparsfix ")
    }
  }

  # the factors are estimated like the other free values,
  # they are placed at the end
  if (!is.null(structure_func)) {
    initparsopt <- c(initparsopt, initfactors)
  }

  trparsopt <- initparsopt / (1 + initparsopt)
  trparsopt[which(initparsopt == Inf)] <- 1
  trparsfix <- parsfix / (1 + parsfix)
  trparsfix[which(parsfix == Inf)] <- 1

  # names of the parameters, e.g. lambda_c[1] for the cladogenesis rate of
  # the first trait state, and factor_1 for a factor
  namepars <- TRAISIE_par_names(idparslist)
  namepars_opt <- namepars[as.character(idparsopt)]
  if (!is.null(structure_func) && length(initfactors) > 0) {
    factor_ids <- if (is.null(idfactorsopt)) seq_along(initfactors) else
      idfactorsopt
    namepars_opt <- c(namepars_opt, paste0("factor_", factor_ids))
  }
  DAISIE_verbose_message(
    verbose, 0,
    "You are optimizing: ",
    if (length(namepars_opt) == 0) "nothing" else
      paste(namepars_opt, collapse = " "), "\n",
    "You are fixing: ",
    if (length(idparsfix) == 0) "nothing" else
      paste(namepars[as.character(idparsfix)], collapse = " ")
  )

  optimpars <- c(tol, maxiter, DAISIE_ddd_verbose(verbose))
  DAISIE_ml_problems_reset()

  initloglik <- TRAISIE_loglik_choosepar(trparsopt = trparsopt,
                                         trparsfix = trparsfix,
                                         idparsopt = idparsopt,
                                         idparsfix = idparsfix,
                                         idparslist = idparslist,
                                         structure_func = structure_func,
                                         datalist = datalist,
                                         num_observed_states = num_observed_states,
                                         num_hidden_states = num_hidden_states,
                                         cond = cond,
                                         atol = atol,
                                         rtol = rtol,
                                         methode = methode,
                                         verbose = verbose,
                                         num_threads = num_threads,
                                         sampling = sampling,
                                         n_integration = n_integration)

  print_init_ll(initloglik = initloglik, verbose = verbose)

  if (initloglik == -Inf) {
    stop("The initial parameter values have a likelihood that is
             equal to 0 or below machine precision.
             Try again with different initial values.")
  } else {
    out <- DDD::optimizer(optimmethod = optimmethod,
                          optimpars = optimpars,
                          fun = DAISIE_ml_trace(TRAISIE_loglik_choosepar,
                                                parnames = namepars_opt,
                                                verbose = verbose,
                                                optimmethod = optimmethod),
                          trparsopt = trparsopt,
                          num_cycles = num_cycles,
                          idparsopt = idparsopt,
                          trparsfix = trparsfix,
                          idparsfix = idparsfix,
                          idparslist = idparslist,
                          structure_func = structure_func,
                          datalist = datalist,
                          num_observed_states = num_observed_states,
                          num_hidden_states = num_hidden_states,
                          cond = cond,
                          atol = atol,
                          rtol = rtol,
                          methode = methode,
                          verbose = verbose,
                          num_threads = num_threads,
                          sampling = sampling,
                          n_integration = n_integration)
    DAISIE_ml_problems_report(verbose)
    if (out$conv != 0) {
      stop("Optimization has not converged.
                 Try again with different initial values.")
    } else {
      ml_pars1 <- transform_parameters(as.numeric(unlist(out$par)),
                                       trparsfix,
                                       idparsopt,
                                       idparsfix,
                                       idparslist,
                                       structure_func)
      names(ml_pars1) <- c(
        "ML_lambda_c",
        "ML_mu",
        "ML_gamma",
        "ML_lambda_a",
        "ML_q",
        "p"
      )
      out2 <- list(MLpars = ml_pars1,
                   ML = as.numeric(unlist(out$fvalues)),
                   conv = out$conv)
      # the estimated multipliers (factors), on the normal scale
      if (!is.null(structure_func) && !is.null(idfactorsopt)) {
        trfactors <- utils::tail(as.numeric(unlist(out$par)),
                                 length(idfactorsopt))
        out2$MLfactors <- trfactors / (1 - trfactors)
        names(out2$MLfactors) <- paste0("factor_", idfactorsopt)
      }
      mltrpars <- as.numeric(unlist(out$par))
      DAISIE_ml_print_estimates(parnames = namepars_opt,
                                pars = mltrpars / (1 - mltrpars),
                                loglik = out2$ML,
                                verbose = verbose)
    }
  }
  return(out2)
}

# Names of the parameter ids in idparslist of TRAISIE_ml(): the name of the
# element (lambda_c, mu, gamma, lambda_a, q, p), followed by the trait
# states (or, for a matrix, the transitions) in square brackets if the id is
# not used for all of them
TRAISIE_par_names <- function(idparslist) {
  element_names <- c("lambda_c", "mu", "gamma", "lambda_a", "q", "p")
  ids <- sort(unique(unlist(idparslist)))
  namepars <- stats::setNames(character(length(ids)), as.character(ids))
  for (k in ids) {
    parts <- character(0)
    for (i in seq_along(idparslist)) {
      x <- idparslist[[i]]
      where <- which(x == k)
      if (length(where) == 0) next
      name <- if (i <= length(element_names)) element_names[i] else
        paste0("element", i)
      if (length(where) < length(x)) {
        if (is.matrix(x)) {
          rc <- arrayInd(where, dim(x))
          rn <- if (is.null(rownames(x))) rc[, 1] else rownames(x)[rc[, 1]]
          cn <- if (is.null(colnames(x))) rc[, 2] else colnames(x)[rc[, 2]]
          name <- paste0(name, "[", paste(paste0(rn, "->", cn),
                                          collapse = ","), "]")
        } else {
          name <- paste0(name, "[", paste(where, collapse = ","), "]")
        }
      }
      parts <- c(parts, name)
    }
    namepars[as.character(k)] <- paste(parts, collapse = "/")
  }
  return(namepars)
}

#' @keywords internal
TRAISIE_loglik_choosepar <- function(trparsopt,
                                     trparsfix,
                                     idparsopt,
                                     idparsfix,
                                     idparslist,
                                     structure_func,
                                     datalist,
                                     num_observed_states,
                                     num_hidden_states,
                                     cond = cond,
                                     atol,
                                     rtol,
                                     methode,
                                     verbose,
                                     num_threads,
                                     sampling = sampling,
                                     n_integration = n_integration) {
  alltrpars <- c(trparsopt, trparsfix)

  loglik <- NA

  if (max(alltrpars) > 1 || min(alltrpars) < 0) {
    loglik <- -Inf
  } else {
    pars1 <- transform_parameters(trparsopt, trparsfix,
                                  idparsopt, idparsfix,
                                  idparslist, structure_func)

    loglik <- DAISIE_loglik_for_optimizer(TRAISIE_loglik_CS(parameter = pars1,
                                datalist = datalist,
                                methode = methode,
                                atol = atol,
                                rtol = rtol,
                                num_observed_states =
                                  num_observed_states,
                                num_hidden_states = num_hidden_states,
                                cond = cond,
                                verbose = verbose,
                                num_threads = num_threads,
                                sampling = sampling,
                                n_integration = n_integration),
                                verbose = verbose)

    if (is.nan(loglik) || is.na(loglik)) {
      DAISIE_ml_problem("nan", verbose = verbose)
      loglik <- -Inf
    }
  }
  return(loglik)
}
