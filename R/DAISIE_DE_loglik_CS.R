DAISIE_DE_loglik <- function(pars1,
                             brts,
                             missnumspec,
                             stac,
                             methode,
                             reltolint = 1e-15,
                             abstolint = 1e-15,
                             sampling = 'rho',
                             n_method = if (sampling == 'rho') NA else 'power_series') {
  n_method <- DAISIE_DE_n_method(sampling = sampling, n_method = n_method)
  S <- length(brts) - 1
  fac <- S * (log(S) - log(S + missnumspec))
  # An endemic clade with a maximum colonization time and only one sampled
  # species (and possibly missing species) is an endemic singleton with a
  # maximum colonization time (as in DAISIE_loglik_CS).
  if (stac == 6 && length(brts) == 2) {
    stac <- 5
  }
  # A clade with a recorded branching event is impossible without
  # cladogenesis (the D variables are then exactly 0, which the n-sampling
  # methods cannot take the logarithm of). For stac 8 and 9 the third time is
  # a minimum colonization time, not a branching time.
  if (pars1[1] == 0 && stac %in% c(2, 3, 6, 7) && length(brts) > 2) {
    return(-Inf)
  }
  if( stac == 0) {
    loglikelihood <- DAISIE_DE_logp0(island_age = brts[1],
                                     pars1 = pars1,
                                     reltolint = reltolint,
                                     abstolint = abstolint,
                                     methode = methode)
  } else if (stac == 1 || stac == 4 || stac == 8) {
    loglikelihood <- DAISIE_DE_logpNE(brts = brts,
                                      pars1 = pars1,
                                      stac = stac,
                                      methode = methode,
                                      reltolint = reltolint,
                                      abstolint = abstolint)

  } else if (((stac == 2 || stac == 3 || stac == 5 || stac == 7) && length(brts) == 2) || stac == 9) {
    if(sampling == 'rho' || missnumspec == 0)
      loglikelihood <- DAISIE_DE_logpES(brts = brts,
                                        missnumspec = missnumspec,
                                        stac = stac,
                                        pars1 = pars1,
                                        methode = methode,
                                        reltolint = reltolint,
                                        abstolint = abstolint) + fac
    else
      loglikelihood <- DAISIE_DE_n(DAISIE_DE_function = DAISIE_DE_logpES,
                                   brts = brts,
                                   missnumspec = missnumspec,
                                   stac = stac,
                                   pars1 = pars1,
                                   methode = methode,
                                   reltolint = reltolint,
                                   abstolint = abstolint,
                                   n_method = n_method)
  } else if (((stac == 2 || stac == 3 || stac == 5 || stac == 7) && length(brts) > 2) || stac == 6) {
    if(sampling == 'rho' || missnumspec == 0)
      loglikelihood <- DAISIE_DE_logpEC(brts = brts,
                                        missnumspec = missnumspec,
                                        stac = stac,
                                        pars1 = pars1,
                                        methode = methode,
                                        reltolint = reltolint,
                                        abstolint = abstolint) + fac
    else
      loglikelihood <- DAISIE_DE_n(DAISIE_DE_function = DAISIE_DE_logpEC,
                                   brts = brts,
                                   missnumspec = missnumspec,
                                   stac = stac,
                                   pars1 = pars1,
                                   methode = methode,
                                   reltolint = reltolint,
                                   abstolint = abstolint,
                                   n_method = n_method)
  } else {
    stop("Unknown stac value: ", stac)
  }
  return(loglikelihood)
}

#' @name DAISIE_DE_loglik_CS
#' @title Computes the loglikelihood of the DAISIE_DE model given data and a set
#' of model parameters
#' @description Computes the loglikelihood of the DAISIE_DE model given
#' colonization and branching times for lineages on an island, and a set of model
#' parameters. The output is a loglikelihood value
#' @inheritParams default_params_doc
#' @param pars1 Contains the model parameters: \cr \cr
#' \code{pars1[1]} corresponds to lambda^c (cladogenesis rate) \cr
#' \code{pars1[2]} corresponds to mu (extinction rate of endemic species) \cr
#' \code{pars1[3]} corresponds to mu2 (extinction rate of non-endemic species) \cr
#' \code{pars1[4]} corresponds to gamma (immigration rate) \cr
#' \code{pars1[5]} corresponds to lambda^a (anagenesis rate) \cr
#' @param pars2 Contains the model settings \cr \cr
#' \code{pars2[1]} irrelevant for DAISIE_DE \cr
#' \code{pars2[2]} irrelevant for DAISIE_DE \cr
#' \code{pars2[3]} corresponds to cond = setting of conditioning\cr \cr
#' cond = 0 : conditioning on island age \cr
#' cond = 1 : conditioning on island age and non-extinction of the island biota \cr \cr
#' cond > 1 : conditioning on island age and having at least cond colonizations on the island \cr \cr
#' \code{pars2[4]} sets the level of output, as \code{verbose} in
#' \code{\link{DAISIE_ML}()}: with 3 or higher the loglikelihood of each
#' clade and of the island and notes on numerical problems are printed;
#' otherwise nothing is printed.
#' @param datalist Data object containing information on colonization and
#' branching times. This object can be generated using the DAISIE_dataprep
#' function, which converts a user-specified data table into a data object, but
#' the object can of course also be entered directly. It is an R list object
#' with the following elements.\cr The first element of the list has two or
#' three components:
#' \cr \cr \code{$island_age} - the island age \cr
#' Then, depending on whether a distinction between types is made, we have:\cr
#' \code{$not_present} - the number of mainland lineages that are not present
#' on the island \cr
#' or:\cr
#' \code{$not_present_type1} - the number of mainland lineages of type 1 that are not present on the island \cr
#' \code{$not_present_type2} - the number of mainland lineages of type 2 that
#' are not present on the island \cr \cr
#' The remaining elements of the list
#' each contains information on a single colonist lineage on the island and has
#' 5 components:\cr \cr
#' \code{$colonist_name} - the name of the species or
#' clade that colonized the island \cr
#' \code{$branching_times} - island age and
#' stem age of the population/species in the case of Non-endemic,
#' Non-endemic_MaxAge and Endemic anagenetic species. For cladogenetic species
#' these should be island age and branching times of the radiation including
#' the stem age of the radiation.\cr
#' \code{$stac} - the status of the colonist \cr \cr
#' - Non_endemic_MaxAge: 1 \cr
#' - Endemic: 2 \cr
#' - Endemic&Non_Endemic: 3 \cr
#' - Non_Endemic: 4 \cr
#' - Endemic_Singleton_MaxAge: 5 \cr
#' - Endemic_Clade_MaxAge: 6 \cr
#' - Endemic&Non_Endemic_Clade_MaxAge: 7 \cr
#' - Non_endemic_MaxAge_MinAge: 8 \cr
#' - Endemic_Singleton_MaxAge_MinAge: 9 \cr
#' \code{$missing_species} - number of island species that were not sampled for
#' particular clade (only applicable for endemic clades) \cr
#' \code{$type1or2} - whether the colonist belongs to type 1 or type 2. Currently
#' not implemented for DAISIE_DE \cr
#' @param methode Method of the ODE-solver. See package deSolve for details.
#' Default is "odeint::runge_kutta_cask_karp54"
#' @param sampling Either \code{'n'} (default; exactly \code{missing_species}
#' species are missing) or \code{'rho'} (each species is sampled with
#' probability \code{S / (S + missing_species)}).
#' @param n_method Method used for n-sampling when a clade has missing species:
#' \code{'power_series'} (default) propagates all state variables as power
#' series in the initial value of E and extracts the required coefficient from
#' a single solve; \code{'cauchy'} evaluates the Cauchy contour integral of
#' the rho-sampling likelihood; \code{'central'} and \code{'forward'} use
#' numerical differentiation. If the chosen method fails, the next one in this
#' order is tried. Only used for \code{sampling = 'n'}: with
#' \code{sampling = 'rho'} it is set to \code{NA}, whatever its value. With
#' \code{sampling = 'n'}, \code{NA} or \code{NULL} means
#' \code{'power_series'}.
#' @param abstolint Absolute tolerance of the integration
#' @param reltolint Relative tolerance of the integration
#' @return The loglikelihood
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{DAISIE_ML}}
#' @references O.N. Dehayem et al. 2026. Preprint.
#' @export DAISIE_DE_loglik_CS
DAISIE_DE_loglik_CS <- function( pars1,
                                 pars2,
                                 datalist,
                                 methode = "odeint::runge_kutta_cash_karp54",
                                 abstolint = 1e-15,
                                 reltolint = 1e-15,
                                 equal_extinction = TRUE,
                                 sampling = 'n',
                                 n_method = if (sampling == 'rho') NA else 'power_series') {
  plan <- DAISIE_DE_loglik_CS_plan(pars1 = pars1,
                                   pars2 = pars2,
                                   datalist = datalist,
                                   methode = methode,
                                   abstolint = abstolint,
                                   reltolint = reltolint,
                                   equal_extinction = equal_extinction,
                                   sampling = sampling,
                                   n_method = n_method)
  return(DAISIE_DE_loglik_CS_assemble(plan, DAISIE_eval_units(plan$units)))
}

# Lists the terms of the DAISIE_DE loglikelihood of an island that need to be
# computed: logp0 (one for each type of species) and the likelihoods of the
# clades, where identical clades are computed only once. See
# DAISIE_loglik_CS_plan().
DAISIE_DE_loglik_CS_plan <- function(pars1,
                                     pars2,
                                     datalist,
                                     methode = "odeint::runge_kutta_cash_karp54",
                                     abstolint = 1e-15,
                                     reltolint = 1e-15,
                                     equal_extinction = TRUE,
                                     sampling = 'n',
                                     n_method = if (sampling == 'rho') NA else 'power_series') {
  n_method <- DAISIE_DE_n_method(sampling = sampling, n_method = n_method)

  # Apply equal extinction condition AFTER initializing pars1
  if (equal_extinction) {
    pars1[3] <- pars1[2]
  }
  cond <- pars2[3]
  island_age <- datalist[[1]]$island_age
  parameter <- pars1
  plan <- list(model = "DAISIE_DE", pars1 = pars1, pars2 = pars2, cond = cond)
  p0_unit <- function(pars) {
    list(fun = "DE",
         args = list(pars1 = pars,
                     brts = island_age,
                     missnumspec = 0,
                     stac = 0,
                     methode = methode,
                     reltolint = reltolint,
                     abstolint = abstolint),
         key = paste("DE p0", island_age))
  }
  if (length(parameter) == 5) {
    plan$two_types <- FALSE
    p0_units <- list(p0_unit(pars1))
    if (is.null(datalist[[1]]$not_present)) {
      plan$not_present <- datalist[[1]]$not_present_type1 + datalist[[1]]$not_present_type2
    } else {
      plan$not_present <- datalist[[1]]$not_present
    }
    plan$numimm <- plan$not_present + length(datalist) - 1
    for (i in seq_len(length(datalist) - 1) + 1) {
      datalist[[i]]$type1or2 <- 1
    }
  } else {
    plan$two_types <- TRUE
    numimm <- datalist[[1]]$not_present_type1 + datalist[[1]]$not_present_type2 + length(datalist) - 1
    numimm_type2 <- length(which(unlist(datalist)[which(names(unlist(datalist)) == "type1or2")] == 2))
    numimm_type1 <- length(datalist) - 1 - numimm_type2
    if (!is.na(parameter[11])) {
      if (parameter[11] < numimm_type2 / numimm | parameter[11] > (1 - numimm_type1 / numimm)) {
        plan$result <- -Inf
        return(plan)
      }
      datalist[[1]]$not_present_type2 <- max(0, round(parameter[11] * numimm) - numimm_type2)
      datalist[[1]]$not_present_type1 <- numimm - (length(datalist) - 1) - datalist[[1]]$not_present_type2
    }
    plan$not_present_type1 <- datalist[[1]]$not_present_type1
    plan$not_present_type2 <- datalist[[1]]$not_present_type2
    plan$numimm_type1 <- numimm_type1
    plan$numimm_type2 <- numimm_type2
    p0_units <- list(p0_unit(pars1[1:5]), p0_unit(pars1[6:10]))
  }

  # Clades; identical clades are computed only once
  clade_units <- list()
  plan$clade_unit <- integer(0)
  plan$clade_stac <- integer(0)
  plan$clade_pars <- list()
  if (length(datalist) > 1) {
    keys <- vapply(datalist[-1], DAISIE_clade_key, character(1),
                   fields = c("stac", "branching_times", "missing_species",
                              "type1or2"))
    first <- DAISIE_first_occurrence(keys)
    unique_clades <- which(first == seq_along(first))
    plan$clade_unit <- match(first, unique_clades)
    plan$clade_stac <- vapply(datalist[-1], function(clade) clade$stac, numeric(1))
    plan$clade_pars <- lapply(datalist[-1], function(clade) {
      pars1[(clade$type1or2 - 1) * 5 + (1:5)]
    })
    clade_units <- lapply(unique_clades, function(j) {
      clade <- datalist[[j + 1]]
      list(fun = "DE",
           args = list(pars1 = plan$clade_pars[[j]],
                       brts = clade$branching_times,
                       missnumspec = clade$missing_species,
                       stac = clade$stac,
                       methode = methode,
                       reltolint = reltolint,
                       abstolint = abstolint,
                       sampling = sampling,
                       n_method = n_method),
           key = paste("DE", keys[j]))
    })
  }
  plan$n_p0 <- length(p0_units)
  plan$units <- c(p0_units, clade_units)
  return(plan)
}

# Computes the DAISIE_DE loglikelihood of an island from the values of the
# units of its plan
DAISIE_DE_loglik_CS_assemble <- function(plan, unit_logliks) {
  if (!is.null(plan$result)) {
    return(plan$result)
  }
  cond <- plan$cond
  pars1 <- plan$pars1
  # The conditioning is the same as in DAISIE_loglik_CS() (see
  # logcondprob()): on at least cond colonists, and with two types of species
  # on at least one colonist of each type.
  if (!plan$two_types) {
    logp0 <- unit_logliks[1]
    if (pars1[4] == 0) {
      # without immigration a mainland lineage is never on the island
      logp0 <- 0
    }
    loglik <- plan$not_present * logp0
    logcond <- logcondprob(numcolmin = cond, numimm = plan$numimm, logp0 = logp0,
                           verbose = plan$pars2[4])
    impossible <- DAISIE_impossible_under_cond(
      cond = cond,
      n_type1 = plan$numimm - plan$not_present,
      logcond = logcond)
  } else {
    logp0_type1 <- unit_logliks[1]
    logp0_type2 <- unit_logliks[2]
    if (pars1[4] == 0) logp0_type1 <- 0
    if (pars1[9] == 0) logp0_type2 <- 0
    loglik <- plan$not_present_type1 * logp0_type1 + plan$not_present_type2 * logp0_type2
    logcond <- logcondprob(numcolmin = cond,
                           numimm = c(plan$not_present_type1 + plan$numimm_type1,
                                      plan$not_present_type2 + plan$numimm_type2),
                           logp0 = c(logp0_type1, logp0_type2),
                           verbose = plan$pars2[4])
    impossible <- DAISIE_impossible_under_cond(
      cond = cond,
      n_type1 = plan$numimm_type1,
      n_type2 = plan$numimm_type2,
      logcond = logcond)
  }
  if (impossible) {
    return(-Inf)
  }

  loglik <- loglik - logcond
  clade_logliks <- unit_logliks[-seq_len(plan$n_p0)]
  vec_loglikelihood <- clade_logliks[plan$clade_unit]
  for (i in seq_along(vec_loglikelihood)) {
    print_parameters_and_loglik(
      pars = c(plan$clade_stac[i], plan$clade_pars[[i]]),
      loglik = vec_loglikelihood[i],
      verbose = plan$pars2[4],
      parnames = c("lambda^c", "mu", "K", "gamma", "lambda^a", "prob_init_pres"),
      type = 'clade_loglik'
    )
  }
  loglik <- sum(vec_loglikelihood) + loglik
  if (isTRUE(plan$pars2[4] >= 3)) {
    parnames <- c("lambda^c", "mu_E", "mu_NE", "gamma", "lambda^a",
                  "prob_init_pres")
    if (length(pars1) > length(parnames)) {
      parnames <- paste0("par", seq_along(pars1))
    }
    print_parameters_and_loglik(pars = pars1,
                                loglik = loglik,
                                verbose = plan$pars2[4],
                                parnames = parnames[seq_along(pars1)],
                                type = 'island_loglik')
  }
  return(loglik)
}
