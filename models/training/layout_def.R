# The archipelago layout and the window of the data of the DAISIE_A_NN training: ONE place, read by sim_task.R, merge_stream.R and
# validate.R.  Change it here (and then simulate and train again); one trained model belongs to one layout.
#
# The layout (see ?DAISIE_A_nn_layout): number of islands, connectivity (a type or a matrix of relative dispersal weights), the
# relative colonization weights of the islands (0: the mainland does not reach the island), relative island ages (oldest = 1),
# optional submergence ages, the number of divergence steps k, clado_single, and the number of mainland species M (one number, or
# a range: then M is drawn log-uniformly per simulated archipelago and log M is one of the inputs).  Times are in units of the age
# of the oldest island: the training archipelagos have age 1.
#
# Example: three islands on a line, all reached from the mainland, k = 2, a mainland pool of 1,000 to 10,000 species.
layout <- DAISIE::DAISIE_A_nn_layout(
  n_islands = 3,
  connectivity = "line",
  mainland = c(1, 1, 1),
  island_ages = NULL,
  submergence_ages = NULL,
  k = 2,
  clado_single = "bud",
  M = c(1000, 10000),
  name = "n3_line_k2"
)

# The window of the data that the network is trained for (a statement about the data, not about the parameters).  The species
# are all extant species: those in the phylogenies and the missing ones.
MIN_SPECIES <- 5L          # archipelagos with fewer species are thrown away
MAX_SPECIES <- 5000L       # archipelagos with more species are thrown away
MAX_CLADES  <- 1000L       # archipelagos with more clades (colonizations with extant species) are thrown away
# A simulation is stopped as soon as the species alive in the current clade plus the extant species of the clades simulated
# before exceed MAX_STOP (2 x the window, as in BDR_NN: such an archipelago is far above MAX_SPECIES species), or after MAX_EVENTS
# events (summed over all mainland species).  The stopped draws are counted (separately for the two reasons).
MAX_STOP   <- 10000
MAX_EVENTS <- 2e7
