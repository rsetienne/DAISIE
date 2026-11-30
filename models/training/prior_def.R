# The prior of the DAISIE_A_NN training: ONE place, read by sim_task.R, merge_stream.R and validate.R.  Change it here only (and
# then simulate and train again).
#
# Every one of the 6 parameters (lac, mu, gam, alpha, disp per archipelago age; K, the carrying capacity per mainland species and
# island) has a LOGNORMAL prior, independent of the others.  [L, U] is the central 95% interval:
#       meanlog = ln(sqrt(U * L)),       sdlog = ln(U / L) / 3.92          (3.92 = 2 x 1.96)
# so 2.5% of the draws of a parameter lie below L and 2.5% above U (DAISIE_A_nn_prior()).  gam reaches up to 1 (and beyond), so that
# archipelagos with up to 1,000 colonizations (MAX_CLADES in layout_def.R) occur with a pool of 1,000 to 10,000 mainland species.
prior <- DAISIE::DAISIE_A_nn_prior(
  lower = c(lac = 0.1, mu = 0.1, K = 1,    gam = 1e-4, alpha = 0.1, disp = 0.01),
  upper = c(lac = 100, mu = 100, K = 1000, gam = 1,    alpha = 100, disp = 100)
)
prior_par <- prior$par

# INCOMPLETE SAMPLING (as BDR_NN version 4).  Per archipelago:
#   * the sampling fraction f (the probability that an endemic species is in the phylogenies; the others are missing species, with
#     their islands known; every clade keeps at least one species in its phylogeny) is 1 with probability P_COMPLETE, and otherwise
#     uniform between F_MIN and 1;
#   * the probability g that the colonization time of a clade of one non-endemic species is known (otherwise it is NA, stac 1 in
#     DAISIE) is 1 with probability P_COL_KNOWN, and otherwise uniform between G_MIN and 1.
P_COMPLETE  <- 0.25
F_MIN       <- 0.2
P_COL_KNOWN <- 0.25
G_MIN       <- 0
