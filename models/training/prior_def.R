# The prior of the DAISIE_A_NN training: ONE place, read by sim_task.R, merge_stream.R and validate.R.  Change it here only (and
# then simulate and train again).
#
# Every one of the 6 parameters (lac, mu, gam, alpha, disp per archipelago age; K, the carrying capacity per mainland species and
# island) has a LOGNORMAL prior, independent of the others.  [L, U] is the central 95% interval:
#       meanlog = ln(sqrt(U * L)),       sdlog = ln(U / L) / 3.92          (3.92 = 2 x 1.96)
# so 2.5% of the draws of a parameter lie below L and 2.5% above U (DAISIE_A_nn_prior()).
prior <- DAISIE::DAISIE_A_nn_prior(
  lower = c(lac = 0.1, mu = 0.1, K = 1,    gam = 1e-4, alpha = 0.1, disp = 0.01),
  upper = c(lac = 100, mu = 100, K = 1000, gam = 0.1,  alpha = 100, disp = 100)
)
prior_par <- prior$par
