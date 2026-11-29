# The archipelago layout and the window of the data of the DAISIE_A_NN training: ONE place, read by sim_task.R, merge_stream.R and
# validate.R.  Change it here (and then simulate and train again); one trained model belongs to one layout.
#
# The layout (see ?DAISIE_A_nn_layout): number of islands, connectivity (a type or a matrix of relative dispersal weights), the
# relative colonization weights of the islands (0: the mainland does not reach the island), relative island ages (oldest = 1),
# optional submergence ages, the number of divergence steps k, clado_single, and the number of mainland species M (one number, or
# a range: then M is drawn log-uniformly per simulated archipelago and log M is one of the inputs).  Times are in units of the age
# of the oldest island: the training archipelagos have age 1.
#
# Example (the trial model): three islands on a line, all reached from the mainland, k = 2, 1000 mainland species.
layout <- DAISIE::DAISIE_A_nn_layout(
  n_islands = 3,
  connectivity = "line",
  mainland = c(1, 1, 1),
  island_ages = NULL,
  submergence_ages = NULL,
  k = 2,
  clado_single = "bud",
  M = 1000,
  name = "n3_line_k2"
)

# The window of the data that the network is trained for (a statement about the data, not about the parameters):
MIN_SPECIES <- 5L          # archipelagos with fewer species are thrown away
MAX_SPECIES <- 1000L       # archipelagos with more species are thrown away
# A simulation is stopped as soon as the species alive in the current clade plus the extant species of the clades simulated
# before exceed MAX_STOP (5 x the window: such an archipelago is far above MAX_SPECIES species), or after MAX_EVENTS events
# (summed over all mainland species).  The stopped draws are counted.
MAX_STOP   <- 5000
MAX_EVENTS <- 5e6
