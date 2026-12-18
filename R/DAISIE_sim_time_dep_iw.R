#' Simulates island replicates with an island-wide (IW) diversity-dependent
#' time-dependent process
#'
#' @inheritParams default_params_doc
#'
#' @return A list. The highest level of the least corresponds to each individual
#' replicate. See return for `DAISIE_sim_time_dep()` for details.
DAISIE_sim_time_dep_iw <- function(total_time,
                                   M,
                                   pars,
                                   replicates,
                                   area_pars,
                                   hyper_pars,
                                   nonoceanic_pars,
                                   sample_freq,
                                   island_ontogeny,
                                   sea_level,
                                   peak,
                                   Amax,
                                   Amin,
                                   extcutoff,
                                   cond,
                                   verbose,
                                   use_rcpp = FALSE,
                                   dd_recolonization = FALSE,
                                   record_events = FALSE) {
  island_replicates <- list()
  records <- list()
  area_windows <- get_area_windows(
    total_time = total_time,
    area_pars = area_pars,
    peak = peak,
    island_ontogeny = island_ontogeny,
    sea_level = sea_level,
    Amin = Amin,
    Amax = Amax
  )
  for (rep in 1:replicates) {
    if (cond == 0) {
      number_present <- -1
    } else {
      number_present <- 0
    }
    while (number_present < cond) {
      island_replicates[[rep]] <- DAISIE_sim_core_time_dep(
        time = total_time,
        mainland_n = M,
        pars = pars,
        nonoceanic_pars = nonoceanic_pars,
        island_ontogeny = island_ontogeny,
        sea_level = sea_level,
        hyper_pars = hyper_pars,
        area_pars = area_pars,
        peak = peak,
        Amax = Amax,
        Amin = Amin,
        extcutoff = extcutoff,
        area_windows = area_windows,
          use_rcpp = use_rcpp,
          dd_recolonization = dd_recolonization
      )
      # Only the replicate being simulated counts towards the conditioning,
      # not the replicates simulated before it
      temp_island_replicates <- island_replicates[[rep]]
      stac_vec <- unlist(temp_island_replicates)[which(names(unlist(temp_island_replicates)) == "taxon_list.stac")]
      present <- which(stac_vec != 0)
      number_present <- length(present)
    }
    if (record_events) {
      records[[rep]] <- DAISIE_event_record(list(island_replicates[[rep]]),
                                            mainland_n = M)
    }
    if (verbose == TRUE) {
      message("Island replicate ", rep)
    }
  }
  island_replicates <- DAISIE_format_IW(
    island_replicates = island_replicates,
    time = total_time,
    M = M,
    sample_freq = sample_freq,
    verbose = verbose)
  if (record_events) {
    island_replicates <- DAISIE_attach_event_records(island_replicates,
                                                     records)
  }

  return(island_replicates)
}
