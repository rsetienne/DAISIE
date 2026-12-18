odeproc <- function(
  probs,
  times,
  fun,
  pars,
  rtol,
  atol,
  method,
  dd_recolonization = FALSE
) {
  tshift <- -abs(pars[11])
  pars1 <- c(pars[1:5], pars[12:13])
  pars2 <- c(pars[6:10], pars[12:13])
  # Before the shift (times are negative, so earlier times are smaller) the
  # parameters are pars[1:5], after it pars[6:10]. An interval that ends or
  # starts exactly at the shift belongs to one side (with strict inequalities
  # no case applied there).
  if (times[2] <= tshift) {
    y <- DAISIE_integrate(probs,
                          times[1:2],
                          fun,
                          pars1,
                          rtol = rtol,
                          atol = atol,
                          method = method,
                          dd_recolonization = dd_recolonization)
  } else if (times[1] >= tshift) {
    y <- DAISIE_integrate(probs,
                          times[1:2],
                          fun,
                          pars2,
                          rtol = rtol,
                          atol = atol,
                          method = method,
                          dd_recolonization = dd_recolonization)
  } else {
    probs <- DAISIE_integrate(probs, c(times[1], tshift), fun, pars1, rtol = rtol, atol = atol, method = method,
                              dd_recolonization = dd_recolonization)
    y <- DAISIE_integrate(probs, c(tshift, times[2]), fun, pars2, rtol = rtol, atol = atol, method = method,
                          dd_recolonization = dd_recolonization)
  }
  return(y)
}

# Integration of the two-dimensional system for a maximum colonization time
# (DAISIE_loglik_rhs3) with the parameters before (pars[1:5]) and after
# (pars[6:10]) the shift at time -abs(pars[11]).
odeproc3 <- function(
  probs,
  times,
  pars,
  ddep,
  lx,
  rtol,
  atol,
  method,
  dd_recolonization = FALSE
) {
  tshift <- -abs(pars[11])
  integrate_part <- function(probs, times, pars_part) {
    parslist <- list(pars = pars_part, k = 0, ddep = ddep,
                     nndd = nndivdep_CS(lx1 = lx, lx2 = lx, K = pars_part[3],
                                        k = 0),
                     dd_recolonization = dd_recolonization)
    DAISIE_integrate(probs, times, DAISIE_loglik_rhs3, parslist, rtol = rtol,
                     atol = atol, method = method,
                     dd_recolonization = dd_recolonization)
  }
  if (times[2] <= tshift) {
    return(integrate_part(probs, times, pars[1:5]))
  }
  if (times[1] >= tshift) {
    return(integrate_part(probs, times, pars[6:10]))
  }
  probs <- integrate_part(probs, c(times[1], tshift), pars[1:5])
  return(integrate_part(probs, c(tshift, times[2]), pars[6:10]))
}

divdepvecproc <- function(
  pars,
  lx,
  k1,
  ddep,
  times,
  lac_or_gam
) {
  tshift <- -abs(pars[11])
  if (times < tshift) {
    return(divdepvec(
      lac_or_gam = lac_or_gam,
      pars1 = pars[1:5],
      lx = lx,
      k1 =  k1,
      ddep =  ddep
    ))
  } else {
    return(divdepvec(
      lac_or_gam = lac_or_gam,
      pars1 = pars[6:10],
      lx = lx,
      k1 = k1,
      ddep = ddep
    ))
  }
}

DAISIE_SR_loglik_CS_M1 <- DAISIE_SR_loglik <- function(
  pars1,
  pars2,
  brts,
  stac,
  missnumspec,
  methode = "lsodes",
  abstolint = abstolint,
  reltolint = reltolint,
  dd_recolonization = FALSE
) {
  verbose <- pars2[4]
  if (is.na(verbose)) {
    pars2[4] <- 0
  }
  ddep <- pars2[2]
  lac <- pars1[1]
  mu <- pars1[2]
  K <- pars1[3]
  if (ddep == 0) {
    K <- Inf
  }
  #gam = pars1[4]
  #laa = pars1[5]
  lac2 <- pars1[6]
  mu2 <- pars1[7]
  K2 <- pars1[8]
  if (ddep == 0) {
    K2 <- Inf
  }
  #gam2 = pars1[9]
  #laa2 = pars1[10]
  abstol <- 1e-16
  reltol <- 1e-10
  brts <- -sort(abs(as.numeric(brts)), decreasing = TRUE)
  tshift <- -abs(pars1[11])
  if (length(brts) == 1 & sum(brts == 0) == 1) {
    stop("The branching times contain only a 0. This means the island emerged at the present which is not allowed.");
    loglik <- -Inf
    return(loglik)
  }
  if (!any(brts == 0)) {
    brts[length(brts) + 1] <- 0
  }
  # for stac = 0 and stac = 1, brts will contain origin of island and 0; length = 2; no. species should be 0
  # for stac = 1, brts will contain origin of island and 0; length = 2; no. species should be 1
  # for stac = 4, brts will contain origin of island, colonization event and 0; length = 3; no. species should be 1
  # for stac = 2, brts will contain origin of island, colonization event, branching times, 0; no. species should be no. branching times + 1
  # for stac = 3, brts will contain origin of island, colonization event, branching times, 0; no. species should be no. branching times + 2
  # for stac = 5, brts will contain origin of island, and 0; length = 2; number of species should be 1
  # for stac = 6, brts will contain origin of island, maximum colonization time (usually island age), branching times and 0; number of species should be no. branching times + 1
  # for stac = 7, brts will contain origin of island, maximum colonization time (usually island age), branching times and 0; number of species should be no. branching times + 2
  S <- 0 * (stac == 0) + (stac == 1 || stac == 4 || stac == 5) + (length(brts) - 2) * (stac == 2) + (length(brts) - 1) * (stac == 3) + (length(brts) - 2) * (stac == 6) + (length(brts) - 1) * (stac == 7)
  #S = length(brts) - (stac %% 2 == 1) - 2 * (stac %% 2 == 0) # old code before introduction of stac 6 and 7
  S2 <- S - (stac == 1) - (stac == 3) - (stac == 4) - (stac == 7)
  loglik <- -lgamma(S2 + missnumspec + 1) + lgamma(S2 + 1) + lgamma(missnumspec + 1)
  if (min(pars1) < 0) {
    warning("One or more parameters are negative.\n")
    loglik <- -Inf
    return(loglik)
  }
  kshift <- length(which(brts < tshift)) + 1 - (stac %% 2 == 1) - 2 * (stac %% 2 == 0)
  if ((ddep == 1 | ddep == 11) & (ceiling(K) < kshift | ceiling(K2) < (S + missnumspec))) {
      warning("The proposed value of K is incompatible with the number of species
          in the clade. Likelihood for this parameter set
          will be set to -Inf. \n")
    loglik <- -Inf
    return(loglik)
  }
  N <- length(brts) - 1
  # exception for N = 1 in high lambda case
  if (lac == Inf & lac2 == Inf & mu != Inf &
      mu2 != Inf & missnumspec == 0 & N > 1) {
    loglik <- DAISIE_loglik_high_lambda(pars1, -brts, stac)
  } else {
    # Only with ddmodel 11 do cladogenesis and colonization both stop at K, so
    # that a clade cannot have more than ceiling(K) species. With ddmodel 1 the
    # mainland species can recolonize and become endemic again by anagenesis
    # any number of times, so the state space must not be truncated at K.
    if (ddep == 11) {
      lx <- min(1 + max(missnumspec, ceiling(K), ceiling(K2)), DDD::roundn(pars2[1]) + missnumspec)
    } else {
      lx <- DDD::roundn(pars2[1]) + missnumspec
    }
    if (loglik > -Inf) {
      # in all cases we integrate from the origin of the island to the first branching point (stac > 1) or to the present (stac <= 1)
      probs <- rep(0, 2 * lx + 1)
      probs[1] <- 1
      k1 <- 0
      probs <- odeproc(probs, brts[1:2], DAISIE_loglik_rhs, c(pars1, k1, ddep), rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
      cp <- checkprobs(lv = 2 * lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
      if (stac == 0) {
      # for stac = 0, the integration is from the origin of the island until the present
      # and we evaluate the probability of no clade being present and no immigrant species,
      # but there can be missing species
        loglik <- loglik + log(probs[1 + missnumspec])
      } else {
        if (stac %in% c(1, 5:9)) {
          # A maximum colonization time, treated as in DAISIE_loglik_CS_M1():
          # colonizations before the maximum colonization time do not count.
          # Integration is from the maximum colonization time to the present
          # (stac 1, 5), to the first branching time (stac 6, 7) or to the
          # minimum colonization time (stac 8, 9). If the maximum colonization
          # time equals the island age, the system for Q^0_n, Q^{M,0}_n,
          # Q^0_{M,n} and Q^{M,0}_{M,n} with the last two empty is exact;
          # otherwise the exact two-dimensional system is used. Afterwards
          # (stac 6 to 9) probs holds Q^1_n, Q^{M,1}_n and Q^1_{M,n}.
          epss <- 1.01E-5
          if (abs(brts[2] - brts[1]) >= epss) {
            probs2 <- rep(0, lx + 2 * lx * lx)
            probs2[1:lx] <- probs[(lx + 1):(2 * lx)]
            probs2[(lx + 1):(2 * lx)] <- probs[1:lx]
            probs <- odeproc3(probs2, brts[2:3], pars1, ddep, lx, rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
            rm(probs2)
            probs <- DAISIE_convert_2D_to_1D(probs, lx)
            if (stac %in% c(1, 5)) {
              loglik <- loglik + log(probs[(stac == 1) * 2 * lx + 1 + missnumspec])
            }
          } else {
            probs2 <- rep(0, 4 * lx)
            probs2[1:(2 * lx)] <- probs[1:(2 * lx)]
            probs <- odeproc(probs2, brts[2:3], DAISIE_loglik_rhs1, c(pars1, k1, ddep), rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
            rm(probs2)
            cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
            if (stac %in% c(1, 5)) {
              loglik <- loglik + log((missnumspec + 1) * probs[(stac == 1) * lx + (stac == 5) + 1 + missnumspec])
            } else {
              probs2 <- rep(0, 3 * lx)
              probs2[1:(lx - 1)] <- (1:(lx - 1)) * probs[2:lx]
              probs2[(lx + 1):(2 * lx - 1)] <- (1:(lx - 1)) * probs[(lx + 2):(2 * lx)]
              probs2[2 * lx + 1] <- probs[(lx + 1)]
              probs2[(2 * lx + 2):(3 * lx)] <- probs[(lx + 2):(2 * lx)]
              probs <- probs2
              rm(probs2)
            }
          }
          k1 <- 1
          if (stac %in% c(8, 9)) {
            probs <- odeproc(probs, brts[3:4], DAISIE_loglik_rhs2, c(pars1, k1, ddep), rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
            cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
            loglik <- loglik + log(probs[(stac == 8) * (2 * lx + 1) + (stac == 9) + missnumspec])
          }
        } else if (stac %in% c(2, 3, 4)) {
        # for stac = 2, 3, 4, integration is then from the colonization event until the first branching time (stac = 2 and 3) or the present (stac = 4). We add a set of equations for Q_M,n, the probability that the process is compatible with the data, and speciation has not happened; during this time immigration is not allowed because it would alter the colonization time. After speciation, colonization is allowed again (re-immigration)
        # all probabilities of states with the immigrant present are set to zero and all probabilities of states with endemics present are transported to the state with the colonist present waiting for speciation to happen. We also multiply by the (possibly diversity-dependent) immigration rate
          gamvec <- divdepvecproc(pars1, lx, k1, ddep * (ddep == 11 | ddep == 21), brts[2], "gam")
          recolvec <- get_recol_rate_per_capita(
            gam = ifelse(brts[2] < -abs(pars1[11]), pars1[4], pars1[9]),
            gamvec = gamvec[2:(lx + 1)],
            dd_recolonization = dd_recolonization)
          probs[(2 * lx + 1):(3 * lx)] <- gamvec[1:lx] * probs[1:lx] +
            recolvec * probs[(lx + 1):(2 * lx)]
          probs[1:(2 * lx)] <- 0
          k1 <- 1
          probs <- odeproc(probs, brts[2:3], DAISIE_loglik_rhs2, c(pars1, k1, ddep), rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
          cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
          if (stac == 4) {
            # if stac = 4, we're done and we take an element from Q_M,n
            loglik <- loglik + log(probs[2 * lx + 1 + missnumspec])
          }
        }
        if (stac %in% c(2, 3, 6, 7)) {
          # at the first branching point all probabilities of states Q_M,n are
          # transferred to probabilities where only endemics are present (for
          # stac 2, 3, 6 and 7 probs holds Q^1_n, Q^{M,1}_n and Q^1_{M,n}
          # here, so k1 = 1). Then go through the branching points.
          S1 <- length(brts) - 1
          startk <- 3
          if (S1 >= startk) {
            k1 <- 1
            lacvec <- divdepvecproc(pars1, lx, k1, ddep, brts[3], "lac")
            probs[1:lx] <- lacvec[1:lx] * (probs[1:lx] + probs[(2 * lx + 1):(3 * lx)])
            probs[(lx + 1):(2 * lx)] <- lacvec[2:(lx + 1)] * probs[(lx + 1):(2 * lx)]
            probs <- probs[-c((2 * lx + 2):(3 * lx))]
            probs[2 * lx + 1] <- 0
            for (k in startk:S1) {
              k1 <- k - 1
              probs <- odeproc(probs = probs, times = brts[k:(k + 1)], fun = DAISIE_loglik_rhs, pars = c(pars1, k1, ddep), rtol = reltolint, atol = abstolint, method = methode, dd_recolonization = dd_recolonization)
              cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
              if (k < S1) {
                # speciation event
                lacvec <- divdepvecproc(pars1, lx, k1, ddep, brts[k + 1], "lac")
                probs[1:(2 * lx)] <- c(lacvec[1:lx], lacvec[2:(lx + 1)]) * probs[1:(2 * lx)]
              }
            }
          }
          # we evaluate the probability of the phylogeny with any missing species at the present without (stac = 2 or 6) or with (stac = 3 or 7) the immigrant species
          loglik <- loglik + log(probs[(stac %in% c(3, 7)) * lx + 1 + missnumspec])
        }
      }
    }
  }
  print_parameters_and_loglik(pars = c(stac,pars1[1:5]),
                              loglik = loglik,
                              verbose = verbose,
                              type = 'clade_loglik')
  return(as.numeric(loglik))
}



#' Computes the loglikelihood of the DAISIE model with clade-specific
#' diversity-dependence given data and a set of model parameters that may shift
#' at some time
#'
#' Computes the loglikelihood of the DAISIE model with clade-specific
#' diversity-dependence given colonization and branching times for lineages on
#' an island, and a set of model parameters that may shift at some time
#'
#' The output is a loglikelihood value
#'
#' @aliases DAISIE_SR_loglik_CS DAISIE_SR_loglik_all
#'
#' @inheritParams default_params_doc
#' @param pars1 Contains the model parameters: \cr \cr
#' \code{pars1[1]}
#' corresponds to lambda^c (cladogenesis rate) \cr
#' \code{pars1[2]} corresponds
#' to mu (extinction rate) \cr
#' \code{pars1[3]} corresponds to K (clade-level
#' carrying capacity) \cr
#' \code{pars1[4]} corresponds to gamma (immigration
#' rate) \cr
#' \code{pars1[5]} corresponds to lambda^a (anagenesis rate) \cr
#' \code{pars1[6]} corresponds to lambda^c (cladogenesis rate) after the shift
#' \cr
#' \code{pars1[7]} corresponds to mu (extinction rate) after the shift \cr
#' \code{pars1[8]} corresponds to K (clade-level carrying capacity) after the
#' shift \cr
#' \code{pars1[9]} corresponds to gamma (immigration rate) after the
#' shift \cr
#' \code{pars1[10]} corresponds to lambda^a (anagenesis rate) after
#' the shift \cr
#' \code{pars1[11]} corresponds to the time of shift \cr
#' @param pars2 Contains the model settings \cr \cr
#' \code{pars2[1]} corresponds
#' to lx = length of ODE variable x \cr
#' \code{pars2[2]} corresponds to ddmodel = diversity-dependent model,
#' model of diversity-dependence, which can be one of\cr \cr
#' ddmodel = 0 : no diversity dependence \cr
#' ddmodel = 1 : linear dependence in speciation rate \cr
#' ddmodel = 11: linear dependence in speciation rate and in immigration rate \cr
#' ddmodel = 2 : exponential dependence in speciation rate\cr
#' ddmodel = 21: exponential dependence in speciation rate and in immigration rate\cr \cr
#' \code{pars2[3]} corresponds
#' to cond = setting of conditioning\cr \cr
#' cond = 0 : conditioning on island age \cr
#' cond = 1 : conditioning on island age and non-extinction of the
#' island biota \cr
#' cond > 1 : conditioning on island age and having at least cond colonizations on the island \cr \cr
#' \code{pars2[4]} sets the level of output, as \code{verbose} in
#' \code{\link{DAISIE_ML}()}: with 3 or higher the loglikelihood of each
#' clade and of the island and notes on numerical problems are printed;
#' otherwise nothing is printed.
#' @param datalist Data object containing information on colonization and
#' branching times. This object can be generated using the DAISIE_dataprep
#' function, which converts a user-specified data table into a data object, but
#' the object can of course also be entered directly. It is an R list object
#' with the following elements.\cr
#' The first element of the list has two or three components: \cr \cr
#' \code{$island_age} - the island age \cr
#' Then, depending on whether a distinction between types is made, we have:\cr
#' \code{$not_present} - the number of mainland lineages that are not present
#' on the island \cr
#' The remaining elements of the list each contains
#' information on a single colonist lineage on the island and has 5
#' components:\cr \cr
#' \code{$colonist_name} - the name of the species or clade
#' that colonized the island \cr
#' \code{$branching_times} - island age and stem
#' age of the population/species in the case of Non-endemic, Non-endemic_MaxAge
#' and Endemic anagenetic species. For cladogenetic species these should be
#' island age and branching times of the radiation including the stem age of
#' the radiation.\cr
#' \code{$stac} - the status of the colonist \cr \cr
#' - Non_endemic_MaxAge: 1 \cr * Endemic: 2 \cr
#' - Endemic&Non_Endemic: 3 \cr
#' - Non_endemic: 4 \cr
#' - Endemic_MaxAge: 5 \cr \cr
#' \code{$missing_species} -
#' number of island species that were not sampled for particular clade (only
#' applicable for endemic clades) \cr
#' @param methode Method of the ODE-solver. See package deSolve for details.
#' Default is "lsodes"
#' @param abstolint Absolute tolerance of the integration
#' @param reltolint Relative tolerance of the integration
#'
#' @return The loglikelihood
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{DAISIE_ML}}, \code{\link{DAISIE_sim_cr}}
#' @references Valente, L.M., A.B. Phillimore and R.S. Etienne (2015).
#' Equilibrium and non-equilibrium dynamics simultaneously operate in the
#' Galapagos islands. Ecology Letters 18: 844-852.
#' @keywords models
#' @examples
#'
#' utils::data(Galapagos_datalist_2types)
#' pars1 <- c(0.195442017,0.087959583,Inf,0.002247364,0.873605049,
#'           3755.202241,8.909285094,14.99999923,0.002247364,0.873605049,0.163)
#' pars2 <- c(100,11,0,1)
#' DAISIE_loglik_all(pars1,pars2,Galapagos_datalist_2types)
#'
#' @export DAISIE_SR_loglik_CS
#' @export DAISIE_SR_loglik_all
DAISIE_SR_loglik_CS <- DAISIE_SR_loglik_all <- function(
  pars1,
  pars2,
  datalist,
  methode = "odeint::runge_kutta_cash_karp54",
  CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
  abstolint = 1E-16,
  reltolint = 1E-10) {
  verbose <- pars2[4]
  # is recolonization diversity dependent? (element of CS_version)
  dd_recolonization <- get_dd_recolonization(CS_version)
  pars1 <- as.numeric(pars1)
  check_shift_loglik <- shift_before_certain_brts(datalist, pars1)
  if(check_shift_loglik != 0){
    return(check_shift_loglik)
  }
  cond <- pars2[3]
  # The terms of the likelihood: logp0 and the likelihoods of the clades,
  # where identical clades are computed only once; they are computed in
  # parallel if worker processes are available (see DAISIE_eval_units())
  shift_unit <- function(brts, stac, missnumspec, key) {
    list(fun = "SR",
         args = list(pars1 = pars1[1:10],
                     pars2 = pars2,
                     brts = brts,
                     stac = stac,
                     missnumspec = missnumspec,
                     methode = methode,
                     abstolint = abstolint,
                     reltolint = reltolint,
                     verbose = verbose,
                     tshift = pars1[11],
                     dd_recolonization = dd_recolonization),
         key = key)
  }
  units <- list(shift_unit(brts = datalist[[1]]$island_age,
                           stac = 0,
                           missnumspec = 0,
                           key = paste("SR p0", datalist[[1]]$island_age)))
  clade_unit <- integer(0)
  if (length(datalist) > 1) {
    keys <- vapply(datalist[-1], DAISIE_clade_key, character(1),
                   fields = c("stac", "branching_times", "missing_species"))
    first <- DAISIE_first_occurrence(keys)
    unique_clades <- which(first == seq_along(first))
    clade_unit <- match(first, unique_clades)
    for (j in unique_clades) {
      units[[length(units) + 1]] <- shift_unit(
        brts = datalist[[j + 1]]$branching_times,
        stac = datalist[[j + 1]]$stac,
        missnumspec = datalist[[j + 1]]$missing_species,
        key = paste("SR", keys[j]))
    }
  }
  unit_logliks <- DAISIE_eval_units(units)
  logp0 <- unit_logliks[1]
  if (is.null(datalist[[1]]$not_present)) {
    not_present <- (datalist[[1]]$not_present_type1 + datalist[[1]]$not_present_type2)
  } else {
    not_present <- datalist[[1]]$not_present
  }
  loglik <- not_present * logp0
  numimm <- not_present + length(datalist) - 1
  logcond <- logcondprob(numcolmin = cond,numimm = numimm,logp0 = logp0,
                         verbose = verbose)
  # the loglikelihood of each clade (verbose >= 3), printed here, in the main
  # process, also when the clades are computed in parallel
  if (isTRUE(verbose >= 3)) {
    for (i in seq_along(clade_unit)) {
      print_parameters_and_loglik(
        pars = c(datalist[[i + 1]]$stac, pars1),
        loglik = unit_logliks[1 + clade_unit[i]],
        verbose = verbose,
        type = 'clade_loglik')
    }
  }
  if (DAISIE_impossible_under_cond(cond = cond,
                                   n_type1 = length(datalist) - 1,
                                   logcond = logcond)) {
    return(-Inf)
  }
  loglik <- loglik - logcond
  for (i in seq_along(clade_unit)) {
    loglik <- loglik + unit_logliks[1 + clade_unit[i]]
  }
  return(loglik)
}

#### The following functions were written by Torsten Hauffe for his Lake Biwa paper.

par_shift <- function(pars1){
  shift_lac <- pars1[1] != pars1[6]
  shift_mu <- pars1[2] != pars1[7]
  shift_k <- pars1[3] != pars1[8]
  shift_ga <- pars1[4] != pars1[9]
  shift_laa <- pars1[5] != pars1[10]
  shifts <- c(shift_lac, shift_mu, shift_k, shift_ga, shift_laa)
  return(shifts)
}

# Check if there are only colonists with a MaxAge status before the shift
shift_before_certain_brts <- function(datalist, pars1){
  shifts <- par_shift(pars1)
  stac <- unlist(lapply(datalist[-1], function(x) x$stac))
  oldest <- max(unlist(lapply(datalist[-1][stac == 2 | stac == 4], function(x) x$branching_times[2])))
  oldest_non_endemic <- max(unlist(lapply(datalist[-1][stac == 4], function(x) x$branching_times[2])))
  oldest_endemic <- max(unlist(lapply(datalist[-1][stac == 2], function(x) x$branching_times[2])))
  len_brts <- unlist(lapply(datalist[-1], function(x) length(x$branching_times[x$branching_time != 0])))
  oldest_clado <- max(unlist(lapply(datalist[-1][len_brts > 2], function(x) x$branching_times[-1])))
  loglik <- 0
  eps <- 0.01
  # Any shift older than known ages
  if(pars1[11] + eps >= oldest){
    loglik <- -Inf
  }
  # Shift in cladogenesis rate older than colonization times of diversifying lineages
  if(pars1[11] + eps >= oldest_clado & shifts[1]){
    loglik <- -Inf
  }
  # Shift in anagenetic rate older any known non-endemic
  if(pars1[11] + eps >= oldest_non_endemic & shifts[5]){
    loglik <- -Inf
  }
  return(loglik)
}
