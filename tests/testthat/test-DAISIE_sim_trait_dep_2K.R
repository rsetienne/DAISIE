test_that("DAISIE_sim_trait_dep_2K: two trait states with their own K", {
  trait_pars <- create_trait_pars_2K(trans_rate = 0.5, immig_rate2 = 0.05,
                                     ext_rate2 = 0.5, ana_rate2 = 0.1,
                                     clado_rate2 = 0.2, trans_rate2 = 0.2,
                                     M2 = 10, K2 = 20)
  set.seed(1)
  sims <- DAISIE_sim_trait_dep_2K(time = 2, M = 10,
                                  pars = c(0.3, 0.5, 20, 0.05, 0.2),
                                  replicates = 2, trait_pars = trait_pars,
                                  plot_sims = FALSE, verbose = FALSE)
  expect_length(sims, 2)
  expect_equal(sims[[1]][[1]]$island_age, 2)
  expect_equal(sims[[1]][[1]]$not_present + length(sims[[1]]) - 1, 20)
  expect_equal(colnames(sims[[1]][[1]]$stt_all),
               c("Time", "nI", "nA", "nC", "nI2", "nA2", "nC2", "present"))
  set.seed(1)
  iw <- DAISIE_sim_trait_dep_2K(time = 2, M = 10,
                                pars = c(0.3, 0.5, 20, 0.05, 0.2),
                                replicates = 1, divdepmodel = "IW",
                                trait_pars = trait_pars, plot_sims = FALSE,
                                verbose = FALSE)
  expect_equal(colnames(iw[[1]][[1]]$stt_all),
               c("Time", "nI", "nA", "nC", "nI2", "nA2", "nC2"))
  expect_false(is.null(iw[[1]][[1]]$brts_table))
  expect_error(DAISIE_sim_trait_dep_2K(time = 2, M = 10,
                                       pars = c(0.3, 0.5, 20, 0.05, 0.2),
                                       replicates = 1, trait_pars = NULL,
                                       plot_sims = FALSE, verbose = FALSE),
               "One state exist on mainland")
})
