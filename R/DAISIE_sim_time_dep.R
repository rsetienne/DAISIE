#' @title Simulate (non-)oceanic islands with given parameters under a
#'   time-dependent regime
#'
#' @description
#' This function simulates islands with given cladogenesis,
#' extinction, Kprime, immigration and anagenesis parameters, all of which
#' modeled as time-dependent parameters.
#'
#' Time dependency aims to capture the
#' effect of area changes islands undego from their emergence until subsidence.
#' Thus, oceanic, volcanic island ontogeny scenarios can be modeled (by a
#' beta function), as well as the effect of sea level fluctuations (modeled
#' through a sine function). See paramter entry \code{area_pars} for details.
#' Both island ontogeny and sea level fluctuations are allowed to operate
#' simultaneuosly.
#'
#' This function also allows for the simulation of
#' non-oceanic islands, generating islands for which the starting condition
#' includes potential endemic and non-endemic species.
#'
#' @inheritParams default_params_doc
#' @param pars A numeric vector of length five (this is checked) with the
#'   per-unit-area model parameters of the time-dependent model:
#'   \itemize{
#'     \item{\code{pars[1]}: lambda^c (cladogenesis rate) at area 1. The
#'     per-capita rate at time t is \code{lac * A(t)^d * (1 - N / (K * A(t)))},
#'     with \code{d} from \code{hyper_pars}.}
#'     \item{\code{pars[2]}: mu (extinction rate) at area 1. The per-capita
#'     rate at time t is \code{mu * A(t)^(-x)}, with \code{x} from
#'     \code{hyper_pars}.}
#'     \item{\code{pars[3]}: K (carrying capacity) per unit area: the
#'     carrying capacity at time t is \code{K * A(t)}. Hence with a maximum
#'     area of 1000, a K of 0.05 corresponds to about 50 species at the
#'     maximum area. \code{Inf} for diversity independence.}
#'     \item{\code{pars[4]}: gamma (immigration rate) at area 1, with
#'     per-capita rate \code{gam * (1 - N / (K * A(t)))}.}
#'     \item{\code{pars[5]}: lambda^a (anagenesis rate), independent of
#'     area.}
#'   }
#'   The parameters for type 2 species and rate shifts (\code{pars[6]} and
#'   higher) of \code{\link{DAISIE_sim_cr}()} are not used here. The area
#'   A(t) is set by \code{area_pars}, \code{island_ontogeny} and
#'   \code{sea_level}.
#'
#' @return
#' A list. The highest level of the least corresponds to each individual
#' replciate. The first element of each replicate is composed of island
#' information containing:
#' \itemize{
#'   \item{\code{$island_age}: A numeric with the island age.}
#'   \item{\code{$not_present}: A numeric with the number of mainland lineages
#'   that are not present on the island.}
#'   \item{\code{$stt_all}: STT table for all species on the island
#'     (nI - number of non-endemic species; nA - number of anagenetic species,
#'     nC - number of cladogenetic species, present - number of independent
#'     colonizations present)}
#'   \item{\code{$brts_table}: Only for simulations under \code{"IW"}. Table
#' containing information on order of events in the data, for use in maximum
#' likelihood optimization.).}
#' }
#' The subsequent elements of the list pertaining to each replcate contain
#' information on a single colonist lineage on the island and have 4 components:
#' \itemize{
#'   \item{\code{$branching_times}: island age and stem age of the
#'     population/species in the case of Non-endemic, Non-endemic_MaxAge and
#'     Endemic anagenetic species. For cladogenetic species these should
#'     be island age and branching times of the radiation including the
#'     stem age of the radiation.}
#'   \item{\code{$stac}: An integer ranging from 1 to 4
#'   indicating the status of the colonist:}
#'   \enumerate{
#'     \item Non_endemic_MaxAge
#'     \item Endemic
#'     \item Endemic&Non_Endemic
#'     \item Non_endemic_MaxAge
#' }
#' \item{\code{$missing_species}: number of island species that were
#' not sampled for particular clade (only applicable for endemic clades)}
#' \item{\code{$type_1or2}: whether the colonist belongs to type 1 or type 2}
#' }
#' @author Luis Valente and Albert Phillimore
#' @seealso \code{\link{DAISIE_plot_sims}()} for plotting STT of simulation
#' outputs.
#' @family simulation models
#' @references Valente, L.M., A.B. Phillimore and R.S. Etienne (2015).
#' Equilibrium and non-equilibrium dynamics simultaneously operate in the
#' Galapagos islands. Ecology Letters 18: 844-852.
#'
#' Valente, L.M., Etienne, R.S. and Phillimore, A.B. (2014). The effects of
#' island ontogeny on species diversity and phylogeny.
#' Proceedings of the Royal Society B: Biological Sciences 281(1784),
#' p.20133227.
#' @keywords models
#' @export
DAISIE_sim_time_dep <- function(
  time,
  M,
  pars,
  replicates,
  area_pars,
  hyper_pars,
  divdepmodel = "CS",
  nonoceanic_pars = c(0, 0),
  num_guilds = NULL,
  sample_freq = 25,
  plot_sims = TRUE,
  island_ontogeny = "const",
  sea_level = "const",
  extcutoff = 1000,
  cond = 0,
  verbose = TRUE,
  use_rcpp = FALSE,
  dd_recolonization = FALSE,
  record_events = FALSE,
  ...) {
  check_cond_attainable(cond = cond,
                        n_mainland = M,
                        immig_rates = pars[4],
                        initial_presence = isTRUE(nonoceanic_pars[1] > 0))
  check_dd_recolonization(dd_recolonization)
  testit::assert(
    "island_ontogeny is not valid input. Specify 'const',\n
    'beta' or 'triangle'", is_island_ontogeny_input(island_ontogeny)
  )
  testit::assert(
    "sea_level is not valid input. Specify 'const, \n or 'sine'",
    is_sea_level_input(sea_level)
  )

  testit::assert(
    "length(pars) is not five",
    length(pars) == 5
  )
  testit::assert(
    "one hyper parameter must be non-zero for time-dependency",
    hyper_pars$d != 0 || hyper_pars$x != 0)

  total_time <- time

  testit::assert(are_hyper_pars(hyper_pars = hyper_pars))
  testit::assert(are_area_pars(area_pars = area_pars))
  testit::assert(total_time <= area_pars$total_island_age)

  island_ontogeny <- translate_island_ontogeny(island_ontogeny)
  sea_level <- translate_sea_level(sea_level)

  if (island_ontogeny == 1) {
    peak <- calc_peak(total_time,
                      area_pars)
  } else {
    peak <- NULL
  }
  if (island_ontogeny == 2) {
    # triangular ontogeny: the peak must be after the island's birth and
    # before the present, otherwise the area today is not the current area
    testit::assert(
      "With triangular island ontogeny the peak (proportional_peak_t *
      total_island_age) must be after 0 and before the present (time)",
      area_pars$proportional_peak_t > 0 &&
        area_pars$proportional_peak_t * area_pars$total_island_age < total_time
    )
    testit::assert(
      "With triangular island ontogeny the current area cannot be larger
      than the maximum area",
      area_pars$current_area <= area_pars$max_area
    )
  }
  Amax <- get_global_max_area(
    total_time = total_time,
    area_pars = area_pars,
    peak = peak,
    island_ontogeny = island_ontogeny,
    sea_level = sea_level
  )
  Amin <- get_global_min_area(
    total_time = total_time,
    area_pars = area_pars,
    peak = peak,
    island_ontogeny = island_ontogeny,
    sea_level = sea_level
  )

  testit::assert(is.numeric(Amax))
  testit::assert(is.finite(Amax))
  testit::assert(is.numeric(Amin))
  testit::assert(is.finite(Amin))

  if (divdepmodel == "IW") {
    island_replicates <- DAISIE_sim_time_dep_iw(
      total_time = total_time,
      M = M,
      pars = pars,
      replicates = replicates,
      area_pars = area_pars,
      hyper_pars = hyper_pars,
      nonoceanic_pars = nonoceanic_pars,
      sample_freq = sample_freq,
      island_ontogeny = island_ontogeny,
      sea_level = sea_level,
      peak = peak,
      Amax = Amax,
      Amin = Amin,
      extcutoff = extcutoff,
      cond = cond,
      verbose = verbose,
      use_rcpp = use_rcpp,
      dd_recolonization = dd_recolonization,
      record_events = record_events)
  }
  if (divdepmodel == "CS") {
    island_replicates <- DAISIE_sim_time_dep_cs(
      total_time = total_time,
      M = M,
      pars = pars,
      replicates = replicates,
      area_pars = area_pars,
      hyper_pars = hyper_pars,
      nonoceanic_pars = nonoceanic_pars,
      sample_freq = sample_freq,
      island_ontogeny = island_ontogeny,
      sea_level = sea_level,
      peak = peak,
      Amax = Amax,
      Amin = Amin,
      extcutoff = extcutoff,
      cond = cond,
      verbose = verbose,
      use_rcpp = use_rcpp,
      dd_recolonization = dd_recolonization,
      record_events = record_events)
  }
  if (divdepmodel == "GW") {
    island_replicates <- DAISIE_sim_time_dep_gw(
      total_time = total_time,
      M = M,
      pars = pars,
      replicates = replicates,
      area_pars = area_pars,
      hyper_pars = hyper_pars,
      nonoceanic_pars = nonoceanic_pars,
      num_guilds = num_guilds,
      sample_freq = sample_freq,
      island_ontogeny = island_ontogeny,
      sea_level = sea_level,
      peak = peak,
      Amax = Amax,
      Amin = Amin,
      extcutoff = extcutoff,
      verbose = verbose,
      use_rcpp = use_rcpp,
      dd_recolonization = dd_recolonization,
      record_events = record_events)
  }
  if (record_events) {
    # the settings needed for the model rates of DAISIE_realized_rates()
    island_replicates <- DAISIE_add_event_settings(
      island_replicates,
      list(simulation = "time_dep",
           divdepmodel = divdepmodel,
           total_time = total_time,
           M = M,
           pars = pars,
           hyper_pars = hyper_pars,
           area_pars = area_pars,
           island_ontogeny = island_ontogeny,
           sea_level = sea_level,
           peak = peak,
           extcutoff = extcutoff,
           dd_recolonization = dd_recolonization,
           num_guilds = num_guilds))
  }
  if (plot_sims == TRUE) {
    DAISIE_plot_sims(
      island_replicates = island_replicates,
      sample_freq = sample_freq
    )
  }
  return(island_replicates)
}
