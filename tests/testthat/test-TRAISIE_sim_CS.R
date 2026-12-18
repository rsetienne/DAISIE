test_that("TRAISIE_sim_CS: islands with clades of two trait states", {
  trait_pars <- list(immig_rate1 = 0.2, ext_rate1 = 0.3, ana_rate1 = 0.5,
                     clado_rate1 = 1.2,
                     immig_rate2 = 0.2, ext_rate2 = 0.2, ana_rate2 = 0.4,
                     clado_rate2 = 0.8,
                     trans_rate1 = 0, trans_rate2 = 0.6,
                     trans_rate3 = 0.8, trans_rate4 = 0,
                     K1 = Inf, K2 = Inf,
                     p = matrix(c(0, 0.3, 0.3, 0), 2, 2))
  set.seed(5)
  sims <- TRAISIE_sim_CS(total_time = 3, mainland = list(M1 = 5, M2 = 5),
                         trait_pars = trait_pars, replicates = 2,
                         num_observed_states = 2, num_hidden_states = 1,
                         verbose = FALSE)
  expect_length(sims, 2)
  for (island in sims) {
    top <- island[[1]]
    expect_equal(top$island_age, 3)
    expect_equal(top$M, 10)
    expect_equal(top$Mainland_pool_sizes, c(5, 5))
    clades <- island[-1]
    # (a mainland species that colonized again after its earlier colonists
    # became endemic has more than one clade)
    expect_gte(top$not_present + length(clades), 10)
    expect_true(all(vapply(clades, function(clade) {
      is.null(clade$other_clades)
    }, logical(1))))
    expect_equal(sum(top$not_present_by_state), top$not_present)
    # the mainland state of each clade
    roots <- vapply(clades, function(clade) which(clade$root_state == 1),
                    numeric(1))
    expect_true(all(as.numeric(table(factor(roots, levels = 1:2))) +
                      top$not_present_by_state >= c(5, 5)))
    n_species <- 0
    for (clade in clades) {
      n_tips <- length(clade$branching_times) - 1 + clade$missing_species
      # stac 3: the non-endemic species is not in the branching times
      n_species <- n_species + n_tips + (clade$stac == 3)
      expect_length(clade$traits, n_tips)
      expect_true(all(clade$traits %in% 0:1))
      if (n_tips > 1) {
        expect_s3_class(clade$phylogeny, "phylo")
        expect_equal(ape::Ntip(clade$phylogeny), n_tips)
        # the branching times of the tree are those of the clade
        expect_equal(unname(sort(ape::branching.times(clade$phylogeny))),
                     sort(clade$branching_times[-(1:2)]), tolerance = 1e-8)
      }
    }
    # all species at the present are in the clades
    stt <- top$stt_all
    expect_equal(sum(stt[nrow(stt), c("nI", "nA", "nC")]), n_species)
    expect_equal(unname(stt[nrow(stt), "present"]), 10 - top$not_present)
  }
  # the loglikelihood of a simulated island
  parameter <- list(c(1.2, 0.8), c(0.3, 0.2), c(0.2, 0.2), c(0.5, 0.4),
                    matrix(c(0, 0.8, 0.6, 0), 2, 2),
                    matrix(c(0, 0.3, 0.3, 0), 2, 2))
  ll <- TRAISIE_loglik_CS(parameter, sims[[1]], num_observed_states = 2,
                          num_hidden_states = 1)
  expect_true(is.finite(ll))
  # conditioning on at least one colonization
  set.seed(6)
  trait_pars$immig_rate1 <- trait_pars$immig_rate2 <- 0.02
  cond <- TRAISIE_sim_CS(total_time = 1, mainland = list(M1 = 2, M2 = 2),
                         trait_pars = trait_pars, replicates = 3, cond = 1,
                         num_observed_states = 2, num_hidden_states = 1,
                         verbose = FALSE)
  expect_true(all(lengths(cond) >= 2))
})

test_that("all colonizations of a mainland species are kept as clades", {
  # one mainland species that colonizes twice: its first colonist becomes a
  # clade of 14 endemic species, then it colonizes again and the new colonist
  # becomes a clade of 3 endemic species (no transitions)
  trait_pars <- list(immig_rate1 = 0.2, ext_rate1 = 0.3, ana_rate1 = 0.5,
                     clado_rate1 = 1.2,
                     immig_rate2 = 0.2, ext_rate2 = 0.2, ana_rate2 = 0.4,
                     clado_rate2 = 0.8,
                     trans_rate1 = 0, trans_rate2 = 0, trans_rate3 = 0,
                     trans_rate4 = 0, K1 = Inf, K2 = Inf, p = matrix(0, 2, 2))
  set.seed(27)
  core <- DAISIE:::TRAISIE_sim_core(time = 3, mainland = list(1, 0),
                                    trait_pars = trait_pars,
                                    num_observed_states = 2,
                                    num_hidden_states = 1)
  clades <- c(list(core), core$other_clades)
  expect_length(clades, 2)
  n_tips <- vapply(clades, function(clade) {
    length(clade$branching_times) - 1
  }, numeric(1))
  stt <- core$stt_table
  expect_equal(sum(n_tips), sum(stt[nrow(stt), c("nI", "nA", "nC")]))
  expect_equal(sort(n_tips), c(3, 14))
  for (clade in clades) {
    expect_equal(clade$stac, 2)
    expect_length(clade$traits, length(clade$branching_times) - 1)
    expect_equal(ape::Ntip(clade$phylogeny), length(clade$branching_times) - 1)
    expect_equal(clade$root_state, c(1, 0))
  }
  expect_null(clades[[2]]$stt_table)
  # in the formatted island the other clades are clades
  island <- list(list(island_age = 3, not_present = 0),
                 within(core, stt_table <- NULL))
  formatted <- DAISIE:::TRAISIE_add_other_clades(island)
  expect_length(formatted, 3)
  expect_null(formatted[[2]]$other_clades)
  expect_equal(formatted[[3]], core$other_clades[[1]])
  expect_equal(DAISIE:::TRAISIE_add_other_clades(island[1]), island[1])
})
