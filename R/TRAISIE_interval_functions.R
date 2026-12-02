# Colonization rate of each state, weighted by trait_mainland_ancestor (one
# value per state; NA: the state of the mainland ancestor is not known, all
# states count). Same as make_dist_g() in src/TRAISIE_rhs.h, so that the R
# and C++ right-hand sides agree also when trait_mainland_ancestor is not a
# vector of 0s and 1s.
#' @keywords internal
dist_gamma_tma <- function(gamma,
                           trait_mainland_ancestor,
                           num_unique_states) {
  if (num_unique_states == 1 || all(is.na(trait_mainland_ancestor))) {
    return(gamma)
  }
  if (length(trait_mainland_ancestor) != num_unique_states) {
    stop("trait_mainland_ancestor must have one value per state ",
         "(observed x hidden), or be NA.")
  }
  return(gamma * trait_mainland_ancestor)
}

###############
TRAISIE_use_stationary_weights <- function(Q) {

  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  pi <- pracma::null(t(Q))
  diff <- 1
  for (i in 1:dim(pi)[[2]]) {
    if (pi[which.max(abs(pi[, i])), i] < 0) {
      pi[, i] <- -pi[, i]
    }
    if (any(pi[, i] < 0) && max(abs(pi[which(pi[, i] < 0), i])) > 1E-10) {
      warning("Substantial negative weights detected")
    }
    pi[which(pi[, i] < 0), i] <- 0
    pi[, i] <- pi[, i] / sum(pi[, i])
    diff_new <- abs(max(pi[, i])) - abs(min(pi[, i]))
    if (diff_new < diff) {
      diff <- diff_new
      i_choice <- i
    }
  }
  weight_states <- pi[, i_choice]
  return(weight_states)
}
################

#' @keywords internal
TRAISIE_compute_mainland_stationary_weights <- function(stat_weights,
                                                        Mp,
                                                        M,
                                                        num_hidden_states) {

  # Number of mainland species with missing observed trait
  M_NA <- M - sum(Mp)

  # Empirical distribution across observed states
  p <- Mp / sum(Mp)

  # Allocate missing-trait species across observed states
  effective_Mp <- Mp + M_NA * p

  weights <- c()

  for (j in seq_along(Mp)) {

    idx <- ((j - 1) * num_hidden_states + 1):
      (j * num_hidden_states)

    # Stationary distribution within observed state j
    weights_j <- stat_weights[idx]

    if (sum(weights_j) == 0) {

      # No stationary information for the hidden states:
      # distribute uniformly among them
      weights_j <- rep(
        (effective_Mp[j] / M) / num_hidden_states,
        num_hidden_states
      )

    } else {

      # Normalize hidden-state stationary weights within observed state j
      # and give the whole group its empirical observed-state mass
      weights_j <-
        weights_j / sum(weights_j) *
        (effective_Mp[j] / M)
    }

    weights <- c(weights, weights_j)
  }

  # Numerical safety
  weights <- weights / sum(weights)

  return(weights)
}

TRAISIE_compute_likelihood_stationary_weights <- function(Lk_vec,
                                                          Mp,
                                                          M,
                                                          num_hidden_states) {

  weights1 <- c()

  for (j in seq_along(Mp)) {

    idx <- ((j - 1) * num_hidden_states + 1):(j * num_hidden_states)

    weights_j <- Lk_vec[idx]
    if (sum(weights_j) == 0){

      weights_j <- weights_j
    } else{
      weights_j <- weights_j * (Mp[j] / M) / sum(weights_j)

    }
    weights1 <- c(weights1, weights_j)
  }

  weights1 <- weights1 / sum(weights1)

  weights2 <- Lk_vec * (1 - (sum(Mp) / M)) / sum(Lk_vec)

  weights <- weights1 + weights2
  weights <- weights / sum(weights)

  return(weights)
}

TRAISIE_compute_mainland_weights <- function(Mp,
                                             M,
                                             num_hidden_states) {

  # Number of mainland species with missing trait information
  M_NA <- M - sum(Mp)

  # Empirical distribution among observed states
  p <- Mp / sum(Mp)

  # Allocate species with missing traits according to p
  effective_Mp <- Mp + M_NA * p

  # Convert to probabilities across observed states
  weights_observed <- effective_Mp / M

  # Distribute each observed-state probability equally
  # among its hidden states
  weights <- rep(
    weights_observed / num_hidden_states,
    each = num_hidden_states
  )

  return(weights)
}
#############

#' @keywords internal
TRAISIE_interval2 <- function(t, state, parameter) {
  with(as.list(c(state, parameter)), {
    lambdac <- parameter[[1]]
    mu      <- parameter[[2]]
    gamma   <- parameter[[3]]
    lambdaa <- parameter[[4]]
    q       <- parameter[[5]]
    p       <- parameter[[6]]
    trait_mainland_ancestor <- parameter[[7]]
    n <- (length(state) - 1) / 4

    # p must match q's dimensions
    if (!all(dim(p) == dim(q))) {
      stop("p must have the same dimensions as q")
    }

    # element-wise combination of p and q (p[i,j] always pairs with q[i,j])
    pq  <- p * q
    opq <- (1 - p) * q

    dDE     <- numeric(n)
    dDM2    <- numeric(n)
    dDM3    <- numeric(n)
    dE      <- numeric(n)
    t_vec <- rowSums(q)
    DE  <- state[1:n]
    DM2 <- state[(n + 1):(n + n)]
    DM3 <- state[(n + n + 1):(n + n + n)]
    E   <- state[(n + n + n + 1):(n + n + n + n)]
    DA3 <- state[length(state)]
    q_mult_E   <- t(q %*% E)
    q_mult_DE  <- t(q %*% DE)
    q_mult_DM2 <- t(q %*% DM2)
    q_mult_DM3 <- t(q %*% DM3)
    pq_mult_E  <- t(pq %*% E)
    pq_mult_DE <- t(pq %*% DE)
    opq_mult_DM2 <- t(opq %*% DM2)
    opq_mult_DM3 <- t(opq %*% DM3)
    # TODO: pass trait mainland_ancestor to interval functions
    # trait mainland ancestor is vector of probabilities
    dist_gamma <- dist_gamma_tma(gamma,
                                 trait_mainland_ancestor,
                                 n)
    dDE <- -(lambdac + mu + t_vec) * DE +
      2 * lambdac * DE * E +
      q_mult_DE
    dDM2 <- -(lambdac + mu + sum(dist_gamma) + lambdaa + t_vec) * DM2 +
      (lambdaa * DE + 2 * lambdac * DE * E + pq_mult_DE) * DA3 +
      opq_mult_DM2
    dDM3 <- -(lambdac + mu + lambdaa + t_vec + sum(dist_gamma)) * DM3 +
      (mu + lambdaa * E + lambdac * E * E + pq_mult_E) * DA3 +
      opq_mult_DM3 + sum(dist_gamma * DM3)
    dE <- mu - (mu + lambdac + t_vec) * E +
      lambdac * E * E +
      q_mult_E
    dDA3 <- -sum(dist_gamma) * DA3 + sum(dist_gamma * DM3)
    return(list(c(dDE, dDM2, dDM3, dE, dDA3)))
  })
}

#' @keywords internal
TRAISIE_interval3 <- function(t, state, parameter) {
  with(as.list(c(state, parameter)), {
    lambdac <- parameter[[1]]
    mu      <- parameter[[2]]
    gamma   <- parameter[[3]]
    lambdaa <- parameter[[4]]
    q       <- parameter[[5]]
    p       <- parameter[[6]]
    trait_mainland_ancestor <- parameter[[7]]
    n <- (length(state) - 2) / 5

    # p must match q's dimensions
    if (!all(dim(p) == dim(q))) {
      stop("p must have the same dimensions as q")
    }

    # element-wise combination of p and q (p[i,j] always pairs with q[i,j])
    pq  <- p * q
    opq <- (1 - p) * q

    dDE     <- numeric(n)
    dDM1    <- numeric(n)
    dDM2    <- numeric(n)
    dDM3    <- numeric(n)
    dE      <- numeric(n)
    t_vec <- rowSums(q)
    DE  <- state[1:n]
    DM1 <- state[(n + 1):(n + n)]
    DM2 <- state[(n + n + 1):(n + n + n)]
    DM3 <- state[(n + n + n + 1):(n + n + n + n)]
    E   <- state[(n + n + n + n + 1):(n + n + n + n + n)]
    DA2 <- state[length(state) - 1]
    DA3 <- state[length(state)]
    q_mult_E   <- t(q %*% E)
    q_mult_DE  <- t(q %*% DE)
    q_mult_DM1 <- t(q %*% DM1)
    q_mult_DM2 <- t(q %*% DM2)
    q_mult_DM3 <- t(q %*% DM3)
    pq_mult_E    <- t(pq %*% E)
    pq_mult_DE   <- t(pq %*% DE)
    opq_mult_DM1 <- t(opq %*% DM1)
    opq_mult_DM2 <- t(opq %*% DM2)
    opq_mult_DM3 <- t(opq %*% DM3)
    dist_gamma <- dist_gamma_tma(gamma,
                                 trait_mainland_ancestor,
                                 n)
    dDE <- -(lambdac + mu + t_vec) * DE +
      2 * lambdac * DE * E +
      q_mult_DE
    dDM1 <- -(lambdac + mu + sum(dist_gamma) + lambdaa + t_vec) * DM1 +
      (mu + lambdaa * E + lambdac * E * E + pq_mult_E) * DA2 +
      opq_mult_DM1 + sum(dist_gamma * DM2)
    dDM2 <- -(lambdac + mu + lambdaa + t_vec +
                sum(dist_gamma)) * DM2 +
      (mu + lambdaa * E + lambdac * E * E + pq_mult_E) * DA2 +
      (lambdaa * DE + 2 * lambdac * DE * E + pq_mult_DE) * DA3 +
      opq_mult_DM2 +
      sum(dist_gamma * DM2)

    dDM3 <- -(lambdac + mu + lambdaa + t_vec +
                sum(dist_gamma)) * DM3 +
      (mu + lambdaa * E + lambdac * E * E + pq_mult_E) * DA3 +
      opq_mult_DM3 +
      sum(dist_gamma * DM3)
    dE <- mu - (mu + lambdac + t_vec) * E +
      lambdac * E * E +
      q_mult_E
    dDA2 <- -sum(dist_gamma) * DA2 + sum(dist_gamma * DM2)
    dDA3 <- -sum(dist_gamma) * DA3 + sum(dist_gamma * DM3)
    return(list(c(dDE, dDM1, dDM2, dDM3, dE, dDA2, dDA3)))
  })
}

#' @keywords internal
TRAISIE_interval4 <- function(t, state, parameter) {
  with(as.list(c(state, parameter)), {
    lambdac <- parameter[[1]]
    mu      <- parameter[[2]]
    gamma   <- parameter[[3]]
    lambdaa <- parameter[[4]]
    q       <- parameter[[5]]
    p       <- parameter[[6]]
    trait_mainland_ancestor <- parameter[[7]]
    n <- (length(state) - 1) / 2

    # p must match q's dimensions
    if (!all(dim(p) == dim(q))) {
      stop("p must have the same dimensions as q")
    }

    # element-wise combination of p and q (p[i,j] always pairs with q[i,j])
    pq  <- p * q
    opq <- (1 - p) * q

    dDM1 <- numeric(n)
    dDE  <- numeric(n)
    t_vec <- rowSums(q)
    DM1 <- state[1:n]
    E   <- state[(n + 1):(n + n)]
    DA1 <- state[length(state)]
    q_mult_E   <- t(q %*% E)
    q_mult_DM1 <- t(q %*% DM1)
    pq_mult_E    <- t(pq %*% E)
    opq_mult_DM1 <- t(opq %*% DM1)
    dist_gamma <- dist_gamma_tma(gamma,
                                 trait_mainland_ancestor,
                                 n)
    dDM1 <- -(lambdac + mu + lambdaa + t_vec +
                sum(dist_gamma)) * DM1 +
      (mu + lambdaa * E + lambdac * E * E + pq_mult_E) * DA1 +
      opq_mult_DM1 +
      sum(dist_gamma * DM1)
    dE <- mu - (mu + lambdac + t_vec) * E +
      lambdac * E * E +
      q_mult_E
    dDA1 <- -sum(dist_gamma) * DA1 + sum(dist_gamma * DM1)
    return(list(c(dDM1, dE, dDA1)))
  })
}
