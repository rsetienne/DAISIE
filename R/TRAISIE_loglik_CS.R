#' testing function, for comparison with DAISIE
#' @description
#' Computes the likelihood of observed island clades and absent mainland lineages.
#' Supports rho-sampling and missing counts per observed trait state.
#' @export
#' @inheritParams default_params_doc
#' @rawNamespace importFrom(RcppParallel, RcppParallelLibs)
TRAISIE_loglik_CS <- function(
    parameter,
    datalist,
    methode = "odeint::runge_kutta_fehlberg78",
    atol = 1e-15,
    rtol = 1e-15,
    num_observed_states,
    num_hidden_states,
    cond = 1,
    num_threads = 1,
    verbose = FALSE,
    sampling = "rho",
    n_integration = "power_series"
) {


  ## will produce error if sampling is not rho or n
  sampling <- match.arg(sampling, c("rho", "n"))
  if (!n_integration %in% c("power_series", "grid", "hcubature")) {
    stop("Choose 'power_series', 'grid' or 'hcubature'.")
  }



  if (length(datalist) < 1) {
    stop("datalist must contain at least the island data.")
  }
  # An island without colonists (datalist with only the island data) is a
  # valid outcome, but it has probability zero when the likelihood is
  # conditioned on at least one colonist.
  if (length(datalist) == 1 && cond %in% c(1, "proper_cond")) {
    return(-Inf)
  }

  # ------------------------------------------------------------
  # Likelihood for non-present mainland lineages and conditioning
  # ------------------------------------------------------------

  logp0 <- TRAISIE_logp0(
    datalist = datalist,
    parameter = parameter,
    atol = atol,
    rtol = rtol,
    num_observed_states = num_observed_states,
    num_hidden_states = num_hidden_states,
    trait_mainland_ancestor = NA,
    methode = methode
  )
  not_present <- TRAISIE_get_not_present_counts(
    datalist = datalist,
    num_observed_states = num_observed_states,
    num_hidden_states = num_hidden_states
  )
  effective_counts_full <- not_present$effective_counts_full

  # logp0 has length num_observed_states * num_hidden_states

  states_with_absent_species <- effective_counts_full > 0

  loglik <- sum(
    effective_counts_full[states_with_absent_species] *
      logp0[states_with_absent_species]
  )

  # Total mainland lineages: absent lineages plus represented lineages.
  numimm <- not_present$total + length(datalist) - 1
  logcond <- 0

  if (cond %in% c(1, "proper_cond")) {

    # Mainland counts with known observed traits, and unknown-trait counts.
    mainland_by_state <- datalist[[1]]$Mainland_pool_sizes

    # If M is not given, fall back to the unknown-trait species that are absent.
    if (!is.null(datalist[[1]]$M)) {
      mainland_unknown <- datalist[[1]]$M - sum(mainland_by_state)
    } else {
      mainland_unknown <- datalist[[1]]$not_present_NA
    }

    if (is.null(mainland_unknown)) mainland_unknown <- 0

    # Observed-state proportions among known-trait mainland species.
    state_weights <- mainland_by_state / sum(mainland_by_state)

    # Allocate unknown-trait species using those proportions.
    mainland_by_state <- mainland_by_state +
      mainland_unknown * state_weights

    # Split each observed-state count equally across its hidden states.
    # These are allocated counts and may be fractional.
    mainland_counts <- rep(
      mainland_by_state / num_hidden_states,
      each = num_hidden_states
    )

    # Check dimensions, valid counts, and agreement with the mainland total.
    if (length(mainland_counts) != length(logp0) ||
        any(!is.finite(mainland_counts)) ||
        any(mainland_counts < 0)# ||
        #sum(mainland_counts) != numimm
        ) {
      stop("Invalid mainland counts.")
    }

    # Exclude zero-count states to avoid multiplying zero by log(0).
    present_states <- mainland_counts > 0

    # Log probability that all mainland lineages are absent,
    # using the allocated state counts as a plug-in approximation.
    log_p0_all <- sum(
      mainland_counts[present_states] * logp0[present_states]
    )

    # Log probability that at least one mainland lineage is represented.
    logcond <- log(1 - exp(log_p0_all))
    # Conditioning on an impossible event (e.g. no immigration)
    if (!is.finite(logcond)) {
      return(-Inf)
    }
  }

  # Condition the likelihood on at least one represented mainland lineage.
  loglik <- loglik - logcond


  # ------------------------------------------------------------
  # Likelihood of each observed clade
  # ------------------------------------------------------------

  vec_loglikelihood <- numeric(length(datalist) - 1)

  # Identical clades (all elements equal except the name) have the same
  # likelihood, which is computed only once.
  clade_keys <- vapply(datalist[-1], function(clade) {
    clade$colonist_name <- NULL
    digest::digest(clade, algo = "xxhash64")
  }, character(1))
  first_identical <- DAISIE_first_occurrence(clade_keys)

  for (i in seq_len(length(datalist) - 1) + 1) {

    if (first_identical[i - 1] < i - 1) {
      vec_loglikelihood[i - 1] <- vec_loglikelihood[first_identical[i - 1]]
      next
    }

    clade <- datalist[[i]]

    stac <- clade$stac
    brts <- clade$branching_times
    traits <- clade$traits
    phy <- clade$phylogeny
    trait_mainland_ancestor <- clade$root_state

    # Calculate one clade likelihood for the supplied sampling fractions.
    rho_likelihood <- function(sampling_fraction) {
      if (stac %in% c(1, 4)) {
        result <- TRAISIE_logpNE(
          datalist = datalist,
          brts = brts,
          stac = stac,
          traits = traits,
          trait_mainland_ancestor = trait_mainland_ancestor,
          num_observed_states = num_observed_states,
          num_hidden_states = num_hidden_states,
          sampling_fraction = sampling_fraction,
          parameter = parameter,
          atol = atol,
          rtol = rtol,
          methode = methode
        )
      } else if (stac %in% c(2, 3, 5) && length(brts) == 2) {
        result <- TRAISIE_logpES(
          datalist = datalist,
          brts = brts,
          stac = stac,
          traits = traits,
          trait_mainland_ancestor = trait_mainland_ancestor,
          num_observed_states = num_observed_states,
          num_hidden_states = num_hidden_states,
          sampling_fraction = sampling_fraction,
          parameter = parameter,
          atol = atol,
          rtol = rtol,
          methode = methode
        )
      } else if (stac %in% c(2, 3, 5, 6)) {
        result <- TRAISIE_logpEC(
          datalist = datalist,
          brts = brts,
          stac = stac,
          traits = traits,
          trait_mainland_ancestor = trait_mainland_ancestor,
          num_observed_states = num_observed_states,
          num_hidden_states = num_hidden_states,
          sampling_fraction = sampling_fraction,
          parameter = parameter,
          atol = atol,
          rtol = rtol,
          methode = methode,
          phy = phy,
          num_threads = num_threads
        )
      } else if (stac == 8) {
        result <- TRAISIE_logpNE_max_min_age_hidden(
          datalist = datalist,
          brts = brts,
          stac = stac,
          traits = traits,
          trait_mainland_ancestor = trait_mainland_ancestor,
          num_observed_states = num_observed_states,
          num_hidden_states = num_hidden_states,
          sampling_fraction = sampling_fraction,
          parameter = parameter,
          atol = atol,
          rtol = rtol,
          methode = methode
        )
      } else if (stac == 9) {
        result <- TRAISIE_logpES_max_min_age_hidden(
          datalist = datalist,
          brts = brts,
          stac = stac,
          traits = traits,
          trait_mainland_ancestor = trait_mainland_ancestor,
          num_observed_states = num_observed_states,
          num_hidden_states = num_hidden_states,
          sampling_fraction = sampling_fraction,
          parameter = parameter,
          atol = atol,
          rtol = rtol,
          methode = methode
        )
      } else if (stac == 7) {
        stop("stac = 7 needs a likelihood implementation in the underlying TRAISIE code.")
      } else {
        stop("Unknown stac value: ", stac)
      }

      return(result$loglik)
    }

    if (sampling == "rho") {
      vec_loglikelihood[i - 1] <- rho_likelihood(clade$sampling_fraction)
      next
    }



    missing <- clade$missing_species

    # No missing species: use the existing complete-sampling likelihood.
    if (is.null(missing) || all(missing == 0)) {
      vec_loglikelihood[i - 1] <- rho_likelihood(
        rep(1, num_observed_states)
      )
      next
    }

    if (length(missing) != num_observed_states) {
      stop("Supply one missing-species count per observed trait state.")
    }

    # Only these statuses can have missing species.
    if (any(missing > 0) && !stac %in% c(2, 3, 5, 6)) {
      stop("Missing species are only supported for stac 2, 3, 5, 6.")
    }


    # Use power series only when missing species are present.
    if (n_integration == "power_series") {
      vec_loglikelihood[i - 1] <- TRAISIE_n_series(
        datalist = datalist,
        clade = clade,
        parameter = parameter,
        num_observed_states = num_observed_states,
        num_hidden_states = num_hidden_states,
        atol = atol,
        rtol = rtol
      )
      next
    }



    # Positive missing counts require complex-valued ODE calculations.
    # "vode" (R) and the "odeint::" methods (C++) can both do this.
    if (methode != "vode" && !startsWith(methode, "odeint::")) {
      stop("Positive missing-species counts currently require ",
           "methode = 'vode' or an 'odeint::' method.")
    }

    tip_traits <- as.numeric(traits)

    # Tips with an unknown trait (NA): the clade likelihood is the sum over
    # all trait states these tips could have. We try every combination of
    # states for these tips, compute the missing-species likelihood for each
    # combination, and add them up (the power series does the same).
    # Example: 1 unknown tip and 2 states -> 2 combinations (tip = 0, tip = 1).
    unknown_tips <- which(is.na(tip_traits))

    if (num_observed_states ^ length(unknown_tips) > 4096) {
      stop("Too many tips with an unknown trait for n_integration = '",
           n_integration, "'.")
    }

    # One row per combination; with no unknown tips there is one empty row.
    combinations <- matrix(0, nrow = 1, ncol = 0)
    if (length(unknown_tips) > 0) {
      combinations <- as.matrix(expand.grid(
        rep(list(seq_len(num_observed_states) - 1), length(unknown_tips))
      ))
    }

    loglik_per_combination <- numeric(nrow(combinations))

    for (k in seq_len(nrow(combinations))) {

      # rho_likelihood() reads 'traits', so this sets the tip states it uses.
      traits <- tip_traits
      traits[unknown_tips] <- combinations[k, ]

      # Count how many sampled tips are in each observed trait state.
      # Traits are numbered 0, 1, ..., num_observed_states - 1, but tabulate()
      # only counts the numbers 1, 2, 3, ... and silently ignores 0.
      # Adding 1 makes state 0 counted as 1, state 1 counted as 2, etc.,
      # so no tip is lost.
      # Example: traits = c(0, 0, 1, 0)  ->  sampled = c(3, 1)
      #          (3 tips in state 0, 1 tip in state 1)
      sampled <- tabulate(
        traits + 1,
        nbins = num_observed_states
      )

      if (n_integration == "grid") {
        loglik_per_combination[k] <- TRAISIE_n(
          rho_likelihood = rho_likelihood,
          sampled = sampled,
          missing = missing,
          radius = pmin(pmax(missing / pmax(sampled + missing, 1), 0.1), 0.95)
        )
      } else {
        loglik_per_combination[k] <- TRAISIE_n_hcubature(
          rho_likelihood = rho_likelihood,
          sampled = sampled,
          missing = missing
        )
      }
    }

    # Add the likelihoods of all combinations. They are on the log scale, so
    # we take out the largest one first to avoid numbers that are too small.
    largest <- max(loglik_per_combination)
    vec_loglikelihood[i - 1] <- largest +
      log(sum(exp(loglik_per_combination - largest)))

  } # End clade loop

  loglik <- loglik + sum(vec_loglikelihood)

  return(loglik)
}



#' Effective number of non-colonizing mainland species per (observed x hidden)
#' state
#'
#' Reads `not_present_by_state` and `not_present_NA` from `datalist[[1]]`,
#' checks them, distributes the species with unknown state over the observed
#' states in proportion to the known counts, and splits each observed state
#' equally over its hidden states.
#' @return list with `effective_counts_full` (length
#'   num_observed_states * num_hidden_states) and `total`.
#' @keywords internal
#' @noRd
TRAISIE_get_not_present_counts <- function(datalist,
                                           num_observed_states,
                                           num_hidden_states) {
  by_state <- datalist[[1]]$not_present_by_state
  n_na     <- datalist[[1]]$not_present_NA

  if (is.null(by_state)) {
    msg <- "datalist[[1]]$not_present_by_state is missing."
    if (!is.null(datalist[[1]]$not_present) ||
        !is.null(datalist[[1]]$not_present_type1)) {
      msg <- paste(msg, "This looks like a DAISIE datalist (not_present /",
                   "not_present_type1/2); TRAISIE needs the number of",
                   "non-colonizing mainland species per trait state.")
    }
    stop(msg, call. = FALSE)
  }
  if (is.null(n_na)) n_na <- 0   # no species with unknown trait state

  if (!is.numeric(by_state) || length(by_state) != num_observed_states) {
    stop("datalist[[1]]$not_present_by_state must be numeric with one entry ",
         "per observed state (", num_observed_states, "); got length ",
         length(by_state), ".", call. = FALSE)
  }
  if (!is.numeric(n_na) || length(n_na) != 1) {
    stop("datalist[[1]]$not_present_NA must be a single number.",
         call. = FALSE)
  }
  if (anyNA(by_state) || is.na(n_na) || any(by_state < 0) || n_na < 0) {
    stop("not_present_by_state and not_present_NA must be non-negative ",
         "and not NA.", call. = FALSE)
  }

  # distribution over OBSERVED states; uniform if no species have a known state
  p <- if (sum(by_state) > 0) by_state / sum(by_state) else
    rep(1 / num_observed_states, num_observed_states)

  effective_counts_obs  <- by_state + n_na * p
  effective_counts_full <- rep(effective_counts_obs / num_hidden_states,
                               each = num_hidden_states)

  list(effective_counts_full = effective_counts_full,
       total = sum(by_state) + n_na)
}

