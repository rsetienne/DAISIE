# Triangular island ontogeny (island_ontogeny = 2 or "triangle"): the area
# grows linearly from 0 at the island's birth to max_area at
# proportional_peak_t * total_island_age and then declines linearly to
# current_area at the present.

age <- 5
tri_area_pars <- create_area_pars(
  max_area = 10, current_area = 4, proportional_peak_t = 0.3,
  total_island_age = 10, sea_level_amplitude = 0, sea_level_frequency = 0,
  island_gradient_angle = 0
)
tri_sea_area_pars <- create_area_pars(
  max_area = 1000, current_area = 500, proportional_peak_t = 0.2,
  total_island_age = 10, sea_level_amplitude = 1, sea_level_frequency = 2,
  island_gradient_angle = 10
)
ap_vec <- function(ap) {
  unlist(ap)[c("max_area", "current_area", "proportional_peak_t",
               "total_island_age", "sea_level_amplitude",
               "sea_level_frequency", "island_gradient_angle")]
}

test_that("the triangular area is 0 at birth, max_area at the peak and current_area today", {
  # peak at 0.3 * 10 = 3, present at 5 (proportion 0.5)
  expect_equal(
    calc_Atriangle(proptime = c(0, 0.15, 0.3, 0.4, 0.5), proptime_max = 0.3,
                   proptime_curr = 0.5, Amax = 10, Acurr = 4),
    c(0, 5, 10, 7, 4)
  )
  for (tt in c(0, 1.5, 3, 4, 5)) {
    a <- island_area(timeval = tt, total_time = age, area_pars = tri_area_pars,
                     peak = NULL, island_ontogeny = 2, sea_level = 0)
    expect_equal(a, c(0, 5, 10, 7, 4)[match(tt, c(0, 1.5, 3, 4, 5))],
                 info = paste("t =", tt))
    expect_equal(
      island_area_vector(timeval = tt, area_pars = ap_vec(tri_area_pars),
                         island_ontogeny = 2, sea_level = 0,
                         total_time = age, peak = 1),
      a, info = paste("t =", tt)
    )
  }
})

clade_cases <- list(
  list(stac = 0, brts = c(age, 0),         miss = 0),
  list(stac = 2, brts = c(age, 2, 0),      miss = 0),
  list(stac = 2, brts = c(age, 2, 1, 0),   miss = 1),
  list(stac = 4, brts = c(age, 1.5, 0),    miss = 0),
  list(stac = 1, brts = c(age, age, 0),    miss = 0),
  list(stac = 5, brts = c(age, 2.5, 0),    miss = 1),
  list(stac = 6, brts = c(age, 4, 2, 0),   miss = 0),
  list(stac = 9, brts = c(age, 4, 2, 0),   miss = 1)
)
ll_clade_tri <- function(p5, d, x, ap, sea, cl, methode) {
  DAISIE_loglik_CS_M1(
    pars1 = c(p5, d, x, ap_vec(ap), 2, sea, age, 1),
    pars2 = c(20, 11, 0, 0, 2, sea), brts = cl$brts, stac = cl$stac,
    missnumspec = cl$miss, methode = methode
  )
}

test_that("R (lsodes) and C++ (odeint) likelihoods agree for a triangular island", {
  skip_on_cran()
  p5 <- c(0.6, 0.3, 20, 0.05, 0.4)
  for (sc in list(list(ap = tri_area_pars, sea = 0, cases = clade_cases),
                  list(ap = tri_sea_area_pars, sea = 1,
                       cases = clade_cases[c(1, 2, 6)]))) {
    for (cl in sc$cases) {
      info <- paste("sea level", sc$sea, "stac", cl$stac)
      ll_r <- ll_clade_tri(p5, 0.2, 0.3, sc$ap, sc$sea, cl, "lsodes")
      ll_cpp <- ll_clade_tri(p5, 0.2, 0.3, sc$ap, sc$sea, cl,
                             "odeint::runge_kutta_dopri5")
      expect_true(is.finite(ll_r), info = info)
      expect_equal(ll_cpp, ll_r, tolerance = 1e-7, info = info)
    }
  }
})

test_that("with d = x = 0 and K = Inf the triangular area does not matter", {
  # the rates depend on the area only through A^d, A^-x and K * A
  p5 <- c(0.6, 0.3, Inf, 0.05, 0.4)
  for (cl in clade_cases) {
    ll_const <- DAISIE_loglik_CS_M1(
      pars1 = p5, pars2 = c(20, 11, 0, 0, NA, NA), brts = cl$brts,
      stac = cl$stac, missnumspec = cl$miss,
      methode = "odeint::runge_kutta_dopri5"
    )
    expect_equal(
      ll_clade_tri(p5, 0, 0, tri_area_pars, 0, cl,
                   "odeint::runge_kutta_dopri5"),
      ll_const, tolerance = 1e-8, info = paste("stac", cl$stac)
    )
  }
})

test_that("DAISIE_loglik_all checks the triangular area parameters", {
  dl <- list(
    list(island_age = age, not_present = 10),
    list(colonist_name = "a", branching_times = c(age, 2), stac = 2,
         missing_species = 0, type1or2 = 1)
  )
  ll <- function(ap) {
    DAISIE_loglik_all(pars1 = c(0.6, 0.3, 20, 0.05, 0.4, 0.2, 0.3, ap_vec(ap)),
                      pars2 = c(30, 11, 0, 0, 2, 0), datalist = dl,
                      methode = "odeint::runge_kutta_dopri5")
  }
  expect_true(is.finite(ll(tri_area_pars)))
  ap <- tri_area_pars
  ap$proportional_peak_t <- 0 # no growth phase: slope max_area / 0
  expect_error(ll(ap), "must be after 0 and before the present")
  ap <- tri_area_pars
  ap$proportional_peak_t <- 0.6 # peak at 6, after the present (5)
  expect_error(ll(ap), "must be after 0 and before the present")
  ap <- tri_area_pars
  ap$current_area <- 20
  expect_error(ll(ap), "cannot be larger than the maximum area")
})

test_that("DAISIE_sim_time_dep simulates a triangular island", {
  set.seed(1)
  sims <- DAISIE_sim_time_dep(
    time = age, M = 10, pars = c(0.6, 0.3, 20, 0.05, 0.4), replicates = 2,
    area_pars = tri_area_pars, island_ontogeny = "triangle",
    sea_level = "const", hyper_pars = create_hyper_pars(d = 0.2, x = 0.3),
    plot_sims = FALSE, verbose = FALSE
  )
  expect_length(sims, 2)
  expect_equal(sims[[1]][[1]]$island_age, age)
})
