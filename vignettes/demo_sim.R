## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
 collapse = TRUE,
 comment = "#>"
)


## -----------------------------------------------------------------------------
library(DAISIE)


## -----------------------------------------------------------------------------
n_mainland_species <- 1000
island_age <- 4


## -----------------------------------------------------------------------------
n_replicates <- 10


## -----------------------------------------------------------------------------
set.seed(42)


## ----fig.width=7, fig.height=7------------------------------------------------
clado_rate <- 2.550687345 # cladogenesis rate
ext_rate <- 2.683454548 # extinction rate
clade_carr_cap <- Inf # clade-level carrying capacity
imm_rate <- 0.00933207 # immigration rate
ana_rate <- 1.010073119 # anagenesis rate

island_replicates <- DAISIE_sim_cr( 
  time = island_age,
  M = n_mainland_species, 
  pars = c(clado_rate, ext_rate, clade_carr_cap, imm_rate, ana_rate),
  replicates = n_replicates,
  plot_sims = FALSE,
  verbose = FALSE
)
DAISIE_plot_sims(island_replicates = island_replicates)


## ----fig.width=7, fig.height=7------------------------------------------------
clado_rate <- 2.550687345 # cladogenesis rate
ext_rate <- 2.683454548 # extinction rate
clade_carr_cap <- 10.0  # clade-level carrying capacity
imm_rate <- 0.00933207 # immigration rate
ana_rate <- 1.010073119 # anagenesis rate

island_replicates_K <- DAISIE_sim_cr( 
  time = island_age, 
  M = n_mainland_species, 
  pars = c(clado_rate, ext_rate, clade_carr_cap, imm_rate, ana_rate),
  replicates = n_replicates,
  plot_sims = FALSE,
  verbose = FALSE
) 
DAISIE_plot_sims(island_replicates_K)


## ----fig.width=7, fig.height=7------------------------------------------------
clado_rate_1 <- 0.38 # cladogenesis rate
ext_rate_1 <- 0.55 # extinction rate
clade_carr_cap_1 <- Inf  # clade-level carrying capacity
imm_rate_1 <- 0.04 # immigration rate
ana_rate_1 <- 1.10 # anagenesis rate

clado_rate_2 <- 0.38 # cladogenesis rate
ext_rate_2 <- ext_rate_1 # extinction rate
clade_carr_cap_2 <- clade_carr_cap_1  # clade-level carrying capacity
imm_rate_2 <- imm_rate_1 # immigration rate
ana_rate_2 <- ana_rate_1 # anagenesis rate

island_replicates_2types <- DAISIE_sim_cr( 
  time = island_age,
  M = n_mainland_species, 
  pars = c(
    clado_rate_1, ext_rate_1, clade_carr_cap_1, imm_rate_1, ana_rate_1,
    clado_rate_2, ext_rate_2, clade_carr_cap_2, imm_rate_2, ana_rate_2
  ),
  replicates = n_replicates, 
  prop_type2_pool = 0.163,
  plot_sims = FALSE,
  verbose = FALSE
)
DAISIE_plot_sims(island_replicates_2types)

<<<<<<< HEAD
=======

>>>>>>> 274e65d1f5a36a1d15fcf729f9117a12ecd69246
## -----------------------------------------------------------------------------
area_pars <- create_area_pars(
  max_area = 5000,
  current_area = 1500,
  proportional_peak_t = 0.3,
  total_island_age = 12,
  sea_level_amplitude = 0,
  sea_level_frequency = 0,
  island_gradient_angle = 0
)
hyper_pars <- create_hyper_pars(d = 0.25, x = 0.15)
<<<<<<< HEAD
island_age_time <- 10

## ----fig.width=7, fig.height=4------------------------------------------------
time_since_emergence <- seq(0, island_age_time, length.out = 501)
peak <- DAISIE:::calc_peak(total_time = island_age_time, area_pars = area_pars)
area <- sapply(time_since_emergence, function(t) {
  DAISIE:::island_area(timeval = t, total_time = island_age_time,
                       area_pars = area_pars, peak = peak,
                       island_ontogeny = 1, sea_level = 0)
})
plot(island_age_time - time_since_emergence, area, type = "l",
     xlim = c(island_age_time, 0), xlab = "Time before present",
     ylab = "Island area")
=======
current_island_age <- 10


## ----fig.width=7, fig.height=4------------------------------------------------
DAISIE_plot_area(
  current_island_age = current_island_age,
  area_pars = area_pars,
  island_ontogeny = "beta",
  sea_level = "const"
)

>>>>>>> 274e65d1f5a36a1d15fcf729f9117a12ecd69246

## ----fig.width=7, fig.height=7------------------------------------------------
set.seed(42)
island_replicates_time <- DAISIE_sim_time_dep(
<<<<<<< HEAD
  time = island_age_time,
=======
  time = current_island_age,
>>>>>>> 274e65d1f5a36a1d15fcf729f9117a12ecd69246
  M = n_mainland_species,
  pars = c(0.1, 1.5, 0.02, 0.005, 0.3), # lambda^c, mu, K (per area), gamma, lambda^a
  replicates = n_replicates,
  area_pars = area_pars,
  hyper_pars = hyper_pars,
  island_ontogeny = "beta",
  sea_level = "const",
  plot_sims = FALSE,
  verbose = FALSE,
  record_events = TRUE,
  use_rcpp = TRUE
)
DAISIE_plot_sims(island_replicates_time)

<<<<<<< HEAD
## ----fig.width=7, fig.height=7------------------------------------------------
rates <- DAISIE_realized_rates(island_replicates_time)
head(rates[rates$rate == "cladogenesis" & rates$replicate == 1, ])
op <- par(mfrow = c(2, 2), mar = c(4, 4.5, 2, 1))
for (type in c("colonization", "cladogenesis", "anagenesis", "extinction")) {
  r <- rates[rates$replicate == 1 & rates$rate == type & !is.na(rates$realized), ]
  plot(r$time, r$realized, type = "n", xlim = c(island_age_time, 0),
=======

## ----fig.width=7, fig.height=7------------------------------------------------
rates <- DAISIE_realized_rates(island_replicates_time)
head(rates[rates$rate == "cladogenesis" & rates$replicate == 1, ])
par(mfrow = c(2, 2), mar = c(4, 4.5, 2, 1))
for (type in c("colonization", "cladogenesis", "anagenesis", "extinction")) {
  r <- rates[rates$replicate == 1 & rates$rate == type & !is.na(rates$realized), ]
  plot(r$time, r$realized, type = "n", xlim = c(current_island_age, 0),
>>>>>>> 274e65d1f5a36a1d15fcf729f9117a12ecd69246
       ylim = c(0, 2 * max(c(r$realized, r$model))),
       xlab = "Time before present", ylab = "Rate per lineage", main = type)
  segments(r$time, r$lower, r$time, r$upper, col = "grey")
  segments(r$time_start, r$model, r$time_end, r$model, col = "red", lwd = 2)
  points(r$time, r$realized, pch = 16, cex = 0.6)
}
<<<<<<< HEAD
par(op)

## ----eval = FALSE-------------------------------------------------------------
# estimates <- DAISIE_ML(
#   datalist = island_replicates_time[[1]],
#   initparsopt = c(0.1, 1.5, 0.02, 0.005, 0.3, 0.25, 0.15),
#   idparsopt = 1:7,
#   parsfix = NULL,
#   idparsfix = NULL,
#   island_ontogeny = "beta",
#   area_pars = area_pars,
#   ddmodel = 11
# )
# rates_estimates <- DAISIE_realized_rates(island_replicates_time,
#                                          model = estimates,
#                                          replicates = 1)
=======


## ----eval = FALSE-------------------------------------------------------------
## estimates <- DAISIE_ML(
##   datalist = island_replicates_time[[1]],
##   initparsopt = c(0.1, 1.5, 0.02, 0.005, 0.3, 0.25, 0.15),
##   idparsopt = 1:7,
##   parsfix = NULL,
##   idparsfix = NULL,
##   island_ontogeny = "beta",
##   area_pars = area_pars,
##   ddmodel = 11
## )
## rates_estimates <- DAISIE_realized_rates(island_replicates_time,
##                                          model = estimates,
##                                          replicates = 1)
>>>>>>> 274e65d1f5a36a1d15fcf729f9117a12ecd69246

