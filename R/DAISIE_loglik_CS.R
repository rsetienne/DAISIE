#' CS iteration control
#'
#' Sets or retrieves the maximum number of steps (evaluations of the
#' right-hand side of the differential equations) of the C++ ODE solvers of
#' the clade-specific likelihood (\code{methode = "odeint::..."}) for one
#' integration. An integration that needs more steps stops with the error
#' "too many steps"; in the maximum likelihood functions the loglikelihood of
#' that parameter set is then \code{-Inf}. The limit also applies to the
#' worker processes of parallel computation. The maximum likelihood functions
#' have an argument \code{max_steps} that sets the limit during the
#' optimization.
#'
#' @param max_steps The new maximum number of steps; a value of 0 or less
#'   restores the default (1e6). With \code{NULL} (default) the limit is not
#'   changed.
#' @return The current maximum number of steps.
#'
#' @export DAISIE_CS_max_steps
DAISIE_CS_max_steps <- function(max_steps = NULL) {
  return(.Call("daisie_odeint_cs_max_steps", max_steps))
}


#` adams_bashforth and adams_bashforth_moulton integration control
#'
#' Sets or retrieves the factor to calculate the step-size used by the odeint::adams_bashforth[_moulton] solvers.
#'
#' @param factor sets step-size to \code{factor * (t1 - t0)}. \cr
#' @return current factor
#'
#' @export DAISIE_abm_factor
DAISIE_abm_factor <- function(factor) {
  return(.Call("daisie_odeint_abm_factor", factor))
}

# Per-capita rates of cladogenesis, extinction, colonization (by a mainland
# species that is not present as a non-endemic) and anagenesis as a function of
# the total number of species num_spec, for the diversity-dependence model
# ddep. Used for the one-dimensional systems (DAISIE_loglik_rhs_precomp) and
# for the two-dimensional system (DAISIE_loglik_rhs_precomp2), so that both
# use the same model. The result has the dimensions of num_spec.
DAISIE_rates_per_capita_ddep <- function(num_spec, lac, mu, K, gam, laa, ddep)
{
  ones <- rep(1, length(num_spec))
  if (ddep == 0) {
    lacvec <- lac * ones
    muvec <- mu * ones
    gamvec <- gam * ones
  } else if (ddep == 1) {
    lacvec <- pmax(0, lac * (1 - num_spec / K))
    muvec <- mu * ones
    gamvec <- gam * ones
  } else if (ddep == 2) {
    lacvec <- pmax(0, lac * exp(-num_spec / K))
    muvec <- mu * ones
    gamvec <- gam * ones
  } else if (ddep == 11) {
    lacvec <- get_clado_rate_per_capita(lac = lac,
                                        d = 0,
                                        num_spec = num_spec,
                                        K = K,
                                        A = 1)
    muvec <- ones * get_ext_rate_per_capita(mu = mu,
                                            x = 0)
    gamvec <- get_immig_rate_per_capita(gam = gam,
                                        num_spec = num_spec,
                                        K = K,
                                        A = 1)
  } else if (ddep == 21) {
    lacvec <- pmax(0, lac * exp(-num_spec / K))
    muvec <- mu * ones
    gamvec <- pmax(0, gam * exp(-num_spec / K))
  } else if (ddep == 3) {
    lacvec <- lac * ones
    muvec <- mu * (1 + num_spec / K)
    gamvec <- gam * ones
  } else {
    stop("ddmodel ", ddep, " is not available in the clade-specific likelihood.")
  }
  res <- list(lac = lacvec, mu = muvec, gam = gamvec, laa = laa * ones)
  if (!is.null(dim(num_spec))) {
    res <- lapply(res, function(v) array(v, dim = dim(num_spec)))
  }
  return(res)
}

DAISIE_loglik_rhs_precomp <- function(pars, lx, dd_recolonization = FALSE)
{
  lac <- pars[1]
  mu <- pars[2]
  K <- pars[3]
  gam <- pars[4]
  laa <- pars[5]
  kk <- pars[6]
  ddep <- pars[7]

  nn <- -2:(lx + 2 * kk + 1)
  lnn <- length(nn)
  nn <- pmax(rep(0, lnn), nn)

  rates <- DAISIE_rates_per_capita_ddep(num_spec = nn, lac = lac, mu = mu,
                                        K = K, gam = gam, laa = laa,
                                        ddep = ddep)
  laavec <- rates$laa
  lacvec <- rates$lac
  muvec <- rates$mu
  gamvec <- rates$gam
  # recolonization of the mainland species present as non-endemic: not
  # diversity dependent unless dd_recolonization (block 6, read by rhs1 and rhs2)
  gamrvec <- get_recol_rate_per_capita(gam = gam, gamvec = gamvec,
                                       dd_recolonization = dd_recolonization)
  return(c(laavec, lacvec, muvec, gamvec, nn, gamrvec, kk))
}

DAISIE_loglik_rhs <- function(t, x, parsvec) {
  rhs <- 0
  kk <- parsvec[length(parsvec)]
  lx <- (length(x) - 1)/2
  lnn <- lx + 4 + 2 * kk
  laavec <- parsvec[1:lnn]
  lacvec <- parsvec[(lnn + 1):(2 * lnn)]
  muvec <- parsvec[(2 * lnn + 1):(3 * lnn)]
  gamvec <- parsvec[(3 * lnn + 1):(4 * lnn)]
  nn <- parsvec[(4 * lnn + 1):(5 * lnn)]

  xx1 <- c(0,0,x[1:lx],0) #Q^0_n
  xx2 <- c(0,0,x[(lx + 1):(2 * lx)],0) #Q^{M,0},n
  xx3 <- x[2 * lx + 1] #relict

  nil2lx <- 3:(lx + 2)

  il1 <- nil2lx + kk - 1
  il2 <- nil2lx + kk + 1
  il3 <- nil2lx + kk
  il4 <- nil2lx + kk - 2

  in1 <- nil2lx + 2 * kk - 1
  in2 <- nil2lx + 1
  in3 <- nil2lx + kk

  ix1 <- nil2lx - 1
  ix2 <- nil2lx + 1
  ix3 <- nil2lx
  ix4 <- nil2lx - 2

  dx1 <- laavec[il1 + 1] * xx2[ix1] +
    lacvec[il4 + 1] * xx2[ix4] +
    muvec[il3 + 1] * xx2[ix3] +
    lacvec[il1] * nn[in1] * xx1[ix1] +
    muvec[il2] * nn[in2] * xx1[ix2] +
    -(muvec[il3] + lacvec[il3]) * nn[in3] * xx1[ix3] +
    -gamvec[il3] * xx1[ix3]
  dx2 <- gamvec[il3] * xx1[ix3] +
    lacvec[il1 + 1] * nn[in1] * xx2[ix1] +
    muvec[il2 + 1] * nn[in2] * xx2[ix2] +
    -(muvec[il3 + 1] + lacvec[il3 + 1]) * nn[in3 + 1] * xx2[ix3] +
    -laavec[il3 + 1] * xx2[ix3]
  dx3 <- 0
  return(list(c(dx1,dx2,dx3)))
}

DAISIE_loglik_rhs1 <- function(t, x, parsvec) {
  rhs <- 1
  kk <- parsvec[length(parsvec)]
  lx <- (length(x))/4
  lnn <- lx + 4 + 2 * kk
  laavec <- parsvec[1:lnn]
  lacvec <- parsvec[(lnn + 1):(2 * lnn)]
  muvec <- parsvec[(2 * lnn + 1):(3 * lnn)]
  gamvec <- parsvec[(3 * lnn + 1):(4 * lnn)]
  nn <- parsvec[(4 * lnn + 1):(5 * lnn)]
  gamrvec <- parsvec[(5 * lnn + 1):(6 * lnn)] # recolonization

  xx1 <- c(0,0,x[1:lx],0) #Q^0_n
  xx2 <- c(0,0,x[(lx + 1):(2 * lx)],0) #Q^{M,0}_n
  xx3 <- c(0,0,x[(2 * lx + 1):(3 * lx)],0) #Q^0_{M,n}
  xx4 <- c(0,0,x[(3 * lx + 1):(4 * lx)],0) #Q^{M,0}_{M,n}

  nil2lx <- 3:(lx + 2)

  il1 <- nil2lx + kk - 1
  il2 <- nil2lx + kk + 1
  il3 <- nil2lx + kk
  il4 <- nil2lx + kk - 2

  in1 <- nil2lx + 2 * kk - 1
  in2 <- nil2lx + 1
  in3 <- nil2lx + kk
  in4 <- nil2lx - 1

  ix1 <- nil2lx - 1
  ix2 <- nil2lx + 1
  ix3 <- nil2lx
  ix4 <- nil2lx - 2

  dx1 <- lacvec[il1] * nn[in1] * xx1[ix1] +
    laavec[il1 + 1] * xx2[ix1] +
    lacvec[il4 + 1] * xx2[ix4] +
    muvec[il2] * nn[in2] * xx1[ix2] +
    muvec[il3 + 1] * xx2[ix3] +
    -(muvec[il3] + lacvec[il3]) * nn[in3] * xx1[ix3] +
    -gamvec[il3] * xx1[ix3]

  dx2 <- gamvec[il3] * xx1[ix3] +
    gamvec[il3] * xx3[ix3] +
    gamrvec[il3 + 1] * xx4[ix3] +
    lacvec[il1 + 1] * nn[in1] * xx2[ix1] +
    muvec[il2 + 1] * nn[in2] * xx2[ix2] +
    -(muvec[il3 + 1] + lacvec[il3 + 1]) * nn[in3] * xx2[ix3] +
    -(laavec[il3 + 1] + lacvec[il3 + 1] + muvec[il3 + 1]) * xx2[ix3]

  dx3 <- lacvec[il1] * nn[in1] * xx3[ix1] +
    laavec[il1 + 1] * xx4[ix1] +
    lacvec[il4 + 1] * xx4[ix4] +
    muvec[il2] * nn[in2] * xx3[ix2] +
    muvec[il3 + 1] * xx4[ix3] +
    -(lacvec[il3] + muvec[il3]) * nn[in3] * xx3[ix3] +
    -gamvec[il3] * xx3[ix3]

  dx4 <- lacvec[il1 + 1] * nn[in1] * xx4[ix1] +
    muvec[il2 + 1] * nn[in2] * xx4[ix2] +
    -(lacvec[il3 + 1] + muvec[il3 + 1]) * nn[in3 + 1] * xx4[ix3] +
    -laavec[il3 + 1] * xx4[ix3] +
    -gamrvec[il3 + 1] * xx4[ix3]

  return(list(c(dx1,dx2,dx3,dx4)))
}

DAISIE_loglik_rhs2 <- function(t, x, parsvec) {
  rhs <- 2
  kk <- parsvec[length(parsvec)]
  lx <- (length(x))/3
  lnn <- lx + 4 + 2 * kk
  laavec <- parsvec[1:lnn]
  lacvec <- parsvec[(lnn + 1):(2 * lnn)]
  muvec <- parsvec[(2 * lnn + 1):(3 * lnn)]
  gamvec <- parsvec[(3 * lnn + 1):(4 * lnn)]
  nn <- parsvec[(4 * lnn + 1):(5 * lnn)]
  gamrvec <- parsvec[(5 * lnn + 1):(6 * lnn)] # recolonization

  xx1 <- c(0,0,x[1:lx],0) #Q^1_n
  xx2 <- c(0,0,x[(lx + 1):(2 * lx)],0) #Q^{M,1}_n
  xx3 <- c(0,0,x[(2 * lx + 1):(3 * lx)],0) # Q^1_{M,n}

  nil2lx <- 3:(lx + 2)

  il1 <- nil2lx +kk - 1
  il2 <- nil2lx+kk+1
  il3 <- nil2lx+kk
  il4 <- nil2lx+kk-2

  in1 <- nil2lx+2*kk-1
  in2 <- nil2lx+1
  in3 <- nil2lx+kk
  in4 <- nil2lx-1

  ix1 <- nil2lx-1
  ix2 <- nil2lx+1
  ix3 <- nil2lx
  ix4 <- nil2lx-2

  # inflow:
  # anagenesis in colonist when k = 1: Q_M,n -> Q^1_n; n+k species present
  # cladogenesis in colonist when k = 1: Q_M,n-1 -> Q^1_n;
  # n+k-1 species present; rate twice
  # anagenesis of reimmigrant: Q^M,k_n-1 -> Q^k,n; n+k-1+1 species present
  # cladogenesis of reimmigrant: Q^M,k_n-2 -> Q^k,n;
  # n+k-2+1 species present; rate once
  # extinction of reimmigrant: Q^M,k_n -> Q^k,n; n+k+1 species present
  # cladogenesis in one of the n+k-1 species: Q^k_n-1 -> Q^k_n;
  # n+k-1 species present; rate twice for k species
  # extinction in one of the n+1 species: Q^k_n+1 -> Q^k_n; n+k+1 species
  # present
  # outflow:
  # all events with n+k species present
  dx1 <- (laavec[il3] * xx3[ix3] + 2 * lacvec[il1] * xx3[ix1]) * (kk == 1) +
    laavec[il1 + 1] * xx2[ix1] +
    lacvec[il4 + 1] * xx2[ix4] +
    muvec[il3 + 1] * xx2[ix3] +
    lacvec[il1] * nn[in1] * xx1[ix1] +
    muvec[il2] * nn[in2] * xx1[ix2] +
    -(muvec[il3] + lacvec[il3]) * nn[in3] * xx1[ix3] +
    -gamvec[il3] * xx1[ix3]

  # inflow:
  # immigration when there are n+k species: Q^k,n -> Q^M,k_n;
  # n+k species present
  # cladogenesis in n+k-1 species: Q^M,k_n-1 -> Q^M,k_n;
  # n+k-1+1 species present; rate twice for k species
  # extinction in n+1 species: Q^M,k_n+1 -> Q^M,k_n; n+k+1+1 species present
  # outflow:
  # all events with n+k+1 species present
  dx2 <- gamvec[il3] * xx1[ix3] +
    lacvec[il1 + 1] * nn[in1] * xx2[ix1] +
    muvec[il2 + 1] * nn[in2] * xx2[ix2] +
    -(muvec[il3 + 1] + lacvec[il3 + 1]) * nn[in3 + 1] * xx2[ix3] +
    -laavec[il3 + 1] * xx2[ix3]

  # only when k = 1
  # inflow:
  # cladogenesis in one of the n-1 species: Q_M,n-1 -> Q_M,n;
  # n+k-1 species present; rate once
  # extinction in one of the n+1 species: Q_M,n+1 -> Q_M,n;
  # n+k+1 species present
  # outflow:
  # all events with n+k species present
  dx3 <- lacvec[il1] * nn[in4] * xx3[ix1] +
    muvec[il2] * nn[in2] * xx3[ix2] +
    -(lacvec[il3] + muvec[il3]) * nn[in3] * xx3[ix3] +
    -(laavec[il3] + gamrvec[il3]) * xx3[ix3]

  return(list(c(dx1,dx2,dx3)))
}

nndivdep_CS <- function(lx1, lx2, K, k) {
  nn1 <- c(0, 0, 0:(lx1 + 1))
  nn2 <- c(0, 0, 0:(lx2 + 1))
  lnn1 <- length(nn1)
  lnn2 <- length(nn2)
  nil2lx1 <- 3:(lx1 + 2)
  nil2lx2 <- 3:(lx2 + 2)
  nn <- rowSums(expand.grid(n1 = nn1, n2 = nn2))
  dim(nn) <- c(lnn1, lnn2)
  nils <- array(0, dim = c(lx1 + 4, lx2 + 4))
  divdepfac2D <- pmax(nils, 1 - (nn + k) / K)[nil2lx1, nil2lx2]
  divdepfac2Dmin1 <- pmax(nils, 1 - (nn + k - 1) / K)[nil2lx1, nil2lx2]
  divdepfac2Dplus1 <- pmax(nils, 1 - (nn + k + 1) / K)[nil2lx1, nil2lx2]
  res <- list(lx1 = lx1,
              lx2 = lx2,
              nn = nn,
              divdepfac2D = divdepfac2D,
              divdepfac2Dmin1 = divdepfac2Dmin1,
              divdepfac2Dplus1 = divdepfac2Dplus1)
  return(res)
}

# Conversion of the probabilities of the two-dimensional system
# (Q^{M,0}_{n1}, Q^0_{n1,n2}, Q^{M,0}_{n1,n2}) to Q^1_n, Q^{M,1}_n and
# Q^1_{M,n} at the minimum colonization time or the first branching time:
# Q^1_n = sum over n1 + n2 = n + 1 of n2 Q^0_{n1,n2}, the same for Q^{M,1}_n,
# and Q^1_{M,n} = sum over n1 + n2 = n of Q^{M,0}_{n1,n2}.
DAISIE_convert_2D_to_1D <- function(probs, lx) {
  lx1 <- lx
  lx2 <- lx
  probs2 <- rep(0, 3 * lx)
  probs3 <- probs[(lx1 + 1):(lx1 + lx1 * lx2)]
  dim(probs3) <- c(lx1,lx2)
  probs3[1:lx1,1:(lx2 - 1)] <- probs3[1:lx1,2:lx2] * matrix(1:(lx2 - 1),lx1,lx2 - 1,byrow = T)
  # the last column (n2 = lx2 after the shift) is outside the
  # truncated system and must not keep its old, unweighted values
  probs3[1:lx1,lx2] <- 0
  probs4 <- probs[(lx1 + lx1 * lx2 + 1):(lx1 + 2 * lx1 * lx2)]
  dim(probs4) <- c(lx1,lx2)
  probs5 <- probs4
  probs4[1:lx1,1:(lx2 - 1)] <- probs4[1:lx1,2:lx2] * matrix(1:(lx2 - 1),lx1,lx2 - 1,byrow = T)
  probs4[1:lx1,lx2] <- 0
  for(cnt in 2:(lx + 1)) {
    probs2[cnt - 1] <- sum(probs3[row(probs3) + col(probs3) == cnt])
    probs2[lx + cnt - 1] <- sum(probs4[row(probs4) + col(probs4) == cnt])
    probs2[2 * lx + cnt - 1] <- sum(probs5[row(probs5) + col(probs5) == cnt])
  }
  return(probs2)
}

DAISIE_loglik_rhs_precomp2 <- function(parslist) {
  lac <- parslist$pars[1]
  mu <- parslist$pars[2]
  K <- parslist$pars[3]
  gam <- parslist$pars[4]
  laa <- parslist$pars[5]
  k <- parslist$k
  ddep <- parslist$ddep
  lx1 <- parslist$nndd$lx1
  lx2 <- parslist$nndd$lx2
  nn <- parslist$nndd$nn
  nil2lx1 <- 3:(lx1 + 2)
  nil2lx2 <- 3:(lx2 + 2)
  nil1 <- rep(1, lx1)
  nil2 <- rep(1, lx2)
  # Per-capita rates of the diversity-dependence model ddep, evaluated at the
  # total number of species of the state that the transition starts from.
  # nmat[n1 + 1, n2 + 1] = n1 + n2 (+ k) for Q^0_{n1,n2} and Q^{M,0}_{n1,n2}
  # (in the latter the non-endemic species adds 1); nvec[n1 + 1] = n1 (+ k)
  # for Q^{M,0}_{n1}, which has n1 + 1 species.
  nmat <- nn[nil2lx1, nil2lx2] + k
  nvec <- nmat[, 1]
  rates <- function(shift, num_spec) {
    DAISIE_rates_per_capita_ddep(num_spec = num_spec + shift, lac = lac,
                                 mu = mu, K = K, gam = gam, laa = laa,
                                 ddep = ddep)
  }
  rv_m1 <- rates(-1, nvec)
  rv_0 <- rates(0, nvec)
  rv_p1 <- rates(1, nvec)
  rv_p2 <- rates(2, nvec)
  rm_m1 <- rates(-1, nmat)
  rm_0 <- rates(0, nmat)
  rm_p1 <- rates(1, nmat)
  rm_p2 <- rates(2, nmat)
  # recolonization of the non-endemic present before the maximum colonization
  # time (x1, n1 + 1 species): not diversity dependent unless dd_recolonization
  gamr <- get_recol_rate_per_capita(
    gam = gam, gamvec = rv_p1$gam,
    dd_recolonization = isTRUE(parslist$dd_recolonization))
  cp <- list(
    lx1 = lx1,
    lx2 = lx2,
    # x1 = Q^{M,0}_{n1}
    a1 = rv_0$lac * nn[nil2lx1 - 1],
    a2 = rv_p2$mu * nn[nil2lx1 + 1],
    a3 = (rv_p1$lac + rv_p1$mu) * nn[nil2lx1] +
      gamr + rv_p1$lac + rv_p1$laa + rv_p1$mu,
    # x2 = Q^0_{n1,n2}
    b1 = rm_0$laa,
    b2 = rm_m1$lac,
    b3 = rm_p1$mu,
    b4 = rv_p1$mu,
    b5 = rv_0$laa,
    b6 = rv_m1$lac,
    b7 = rm_m1$lac * nn[nil2lx1 - 1, nil2],
    b8 = rm_m1$lac * nn[nil1, nil2lx2 - 1],
    b9 = rm_p1$mu * nn[nil2lx1 + 1, nil2],
    b10 = rm_p1$mu * nn[nil1, nil2lx2 + 1],
    b11 = (rm_0$lac + rm_0$mu) * nn[nil2lx1, nil2lx2] + rm_0$gam,
    # x3 = Q^{M,0}_{n1,n2}
    c1 = rm_0$gam,
    c2 = gamr,
    c3 = rm_0$lac * nn[nil2lx1 - 1, nil2],
    c4 = rm_0$lac * nn[nil1, nil2lx2 - 1],
    c5 = rm_p2$mu * nn[nil2lx1 + 1, nil2],
    c6 = rm_p2$mu * nn[nil1, nil2lx2 + 1],
    c7 = (rm_p1$lac + rm_p1$mu) * nn[nil2lx1, nil2lx2] + rm_p1$laa +
      rm_p1$lac + rm_p1$mu
  )
  return(cp)
}

DAISIE_loglik_rhs3 <- function(t,x,cp)
{
  rhs <- 3
  lx1 <- cp$lx1
  lx2 <- cp$lx2
  x1 <- x[1:lx1]
  x2 <- x[(lx1 + 1):(lx1 + lx1 * lx2)]
  x3 <- x[(lx1 + lx1 * lx2 + 1):(lx1 + 2 * lx1 * lx2)]
  dim(x2) <- c(lx1 ,lx2)
  dim(x3) <- c(lx1, lx2)
  xx1 <- rep(0,lx1 + 3)
  xx2 <- array(0,dim = c(lx1 + 3, lx2 + 3))
  xx3 <- array(0,dim = c(lx1 + 3, lx2 + 3))
  nil2lx1 <- 3:(lx1 + 2)
  nil2lx2 <- 3:(lx2 + 2)
  xx1[nil2lx1] <- x1
  xx2[nil2lx1, nil2lx2] <- x2
  xx3[nil2lx1, nil2lx2] <- x3
  dx1 <-
    cp$a1 * xx1[nil2lx1 - 1] +
    cp$a2 * xx1[nil2lx1 + 1] -
    cp$a3 * xx1[nil2lx1]
  dx2 <-
    cp$b1 * xx3[nil2lx1, nil2lx2 - 1] +
    cp$b2 * xx3[nil2lx1, nil2lx2 - 2] +
    cp$b3 * xx3[nil2lx1, nil2lx2] +
    cp$b7 * xx2[nil2lx1 - 1, nil2lx2]  +
    cp$b8 * xx2[nil2lx1, nil2lx2 - 1] +
    cp$b9 * xx2[nil2lx1 + 1, nil2lx2] +
    cp$b10 * xx2[nil2lx1, nil2lx2 + 1] -
    cp$b11 * xx2[nil2lx1, nil2lx2]
  dx2[,1] <- dx2[,1] +
    cp$b4 * xx1[nil2lx1] +
    cp$b5 * xx1[nil2lx1 - 1] +
    cp$b6 * xx1[nil2lx1 - 2]
  dim(dx2) <- c(lx1 * lx2, 1)
  dx3 <-
    cp$c1 * xx2[nil2lx1, nil2lx2] +
    cp$c3 * xx3[nil2lx1 - 1, nil2lx2] +
    cp$c4 * xx3[nil2lx1, nil2lx2 - 1]  +
    cp$c5 * xx3[nil2lx1 + 1, nil2lx2] +
    cp$c6 * xx3[nil2lx1, nil2lx2 + 1] -
    cp$c7 * xx3[nil2lx1, nil2lx2]
  dx3[,1] <- dx3[,1] +
    cp$c2 * xx1[nil2lx1]
  dim(dx3) <- c(lx1 * lx2, 1)
  return(list(c(dx1,dx2,dx3)))
}

checkprobs <- function(lv, loglik, probs, verbose) {
  probs <- probs * (probs > 0)
  if (is.na(sum(probs[1:lv])) || is.nan(sum(probs))) {
    loglik <- -Inf
    DAISIE_verbose_message(verbose, 3, "Numerical issues encountered.")
  } else if (sum(probs[1:lv]) <= 0) {
    loglik <- -Inf
    DAISIE_verbose_message(verbose, 3, "Numerical issues encountered.")
  } else {
    loglik <- loglik + log(sum(probs[1:lv]))
    probs[1:lv] <- probs[1:lv] / sum(probs[1:lv])
  }
  return(list(loglik, probs))
}

checkprobs2 <- function(lv, loglik, probs, verbose) {
  probs <- probs * (probs > 0)
  if (is.na(sum(probs)) || is.nan(sum(probs))) {
    loglik <- -Inf
    DAISIE_verbose_message(verbose, 3, "Numerical issues encountered.")
  } else if (sum(probs) <= 0) {
    loglik <- -Inf
    DAISIE_verbose_message(verbose, 3, "Numerical issues encountered.")
  } else {
    sp <- sum(sort(probs))
    loglik <- loglik + log(sp)
    probs <- probs/sp
  }
  return(list(loglik, probs))
}

divdepvec <- function(lac_or_gam,
                      pars1,
                      t = NULL,
                      lx,
                      k1,
                      ddep) {
  island_ontogeny <- pars1[15]
  if (!is.na(island_ontogeny)) {

    # ddep is NOT yet used in the time dependent case

    # lac0 <- parsvec[1]
    # mu0 <- parsvec[2]
    # K0 <- parsvec[3]
    # gam0 <- parsvec[4]
    # laa0 <- parsvec[5]
    # d <- parsvec[6]
    # x <- parsvec[7]
    # area_pars <- parsvec[8:14]
    # island_ontogeny <- parsvec[15]
    # sea_level <- parsvec[16]
    # total_time <- parsvec[17]
    # peak <- parsvec[18]
    area <- island_area_vector(
      timeval = pars1[17] - abs(t),
      area_pars = pars1[8:14],
      island_ontogeny = island_ontogeny,
      sea_level = pars1[16],
      total_time = pars1[17],
      peak = pars1[18]
    )
    if (lac_or_gam == "lac") {
      divdepvector <- get_clado_rate_per_capita(
        lac = pars1[1],
        d = pars1[6],
        num_spec = (0:lx) + k1,
        K = pars1[3],
        A = area
      )
    } else if (lac_or_gam == "gam") {
      divdepvector <- get_immig_rate_per_capita(
        gam = pars1[4],
        num_spec = (0:lx) + k1,
        K = pars1[3],
        A = area
      )
    }
  } else {
    lacgam <- ifelse(lac_or_gam == "lac", pars1[1], pars1[4])
    divdepvector <- divdepvec1(
      lacgam = lacgam,
      K = pars1[3],
      lx = lx,
      k1 = k1,
      ddep = ddep
    )
    #divdepvector <- get_immig_rate_per_capita(gam = lacgam,
    #                                          num_spec = k1 + (0:lx),
    #                                          K = pars1[3],
    #                                          A = 1)
  }
  return(divdepvector)
}

divdepvec1 <- function(lacgam, K, lx, k1, ddep) {
  if (ddep == 1 | ddep == 11) {
    vec <- pmax(rep(0, lx + 1), lacgam * (1 - ( (0:lx) + k1) / K))
  } else {
    if (ddep == 2 | ddep == 21) {
      vec <- pmax(rep(0, lx + 1), lacgam * exp(-((0:lx) + k1) / K))
    } else {
      if (ddep == 0 | ddep == 3) {
        vec <- lacgam * rep(1, lx + 1)
      }
    }
  }
  return(vec)
}

DAISIE_loglik_CS_M1 <- DAISIE_loglik <- function(pars1,
                                                 pars2,
                                                 brts,
                                                 stac,
                                                 missnumspec,
                                                 methode = "odeint::runge_kutta_cash_karp54",
                                                 abstolint = 1E-16,
                                                 reltolint = 1E-10,
                                                 verbose = 0,
                                                 CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n')) {
  # stac = status of the clade formed by the immigrant
  #  . stac == 1 : immigrant is present but has not formed an extant clade
  #  . stac == 2 : immigrant is not present but has formed an extant clade
  #  . stac == 3 : immigrant is present and has formed an extant clade
  #  . stac == 4 : immigrant is present but has not formed an extant clade,
  #  and it is known when it immigrated.
  #  . stac == 5 : immigrant is not present and has not formed an extant clade,
  #  but only an endemic species
  #  . stac == 6 : like 2, but with max colonization time
  #  . stac == 7 : like 3, but with max colonization time
  #  . stac == 8 : like 1, but with min colonization time
  #  . stac == 9 : like 5, but with min colonization time
  # warn if laa becomes Inf
  if (any(is.infinite(pars1[c(1,2,4,5)])) ) {
    DAISIE_verbose_message(verbose, 3, 'One of the parameters is infinite.')
  }
  if(is.na(pars2[4]))
  {
    pars2[4] <- 0
  }
  # is recolonization diversity dependent? (element of CS_version)
  dd_recolonization <- get_dd_recolonization(CS_version)
  ddep <- pars2[2]
  K <- pars1[3]
  if (!is.na(pars2[5])) {
    # K is multiplied by the maximum area, which sets the number of species
    # that must be accommodated. For sea level without island ontogeny this is
    # the current area (the sea level can only lower the area), as the
    # maximum area is not used there (and should be 1 for constant ontogeny).
    max_area <- if (pars2[5] == 0 && isTRUE(pars2[6] == 1)) pars1[9] else pars1[8]
    K <- K * max_area
  }
  if(length(pars1) == 6) {
    probability_of_init_presence <- pars1[6]
    pars1 <- pars1[-6]
  } else {
    probability_of_init_presence <- 0
  }
  brts <- -sort(abs(as.numeric(brts)),decreasing = TRUE)
  if(length(brts) == 1 & sum(brts == 0) == 1)
  {
    stop('The branching times contain only a 0. This means the island emerged at the present which is not allowed.');
    loglik <- -Inf
    return(loglik)
  }
  if (sum(brts == 0) == 0) {
    brts[length(brts) + 1] <- 0
  }
  # for stac = 0, brts will contain origin of island and 0; length = 2;
  # no. species should be 0
  # for stac = 1, brts will contain origin of island, maximum colonization time
  # (usually island age) and 0; length = 3; no. species should be 1
  # for stac = 2, brts will contain origin of island, colonization event,
  # branching times, 0; no. species should be no. branching times + 1
  # for stac = 3, brts will contain origin of island, colonization event,
  # branching times, 0; no. species should be no. branching times + 2
  # for stac = 4, brts will contain origin of island, colonization event and 0;
  # length = 3; no. species should be 1
  # for stac = 5, brts will contain origin of island, maximum colonization time
  # (usually island age), and 0; length = 2; number of species should be 1 (+ missing species)
  # for stac = 6, brts will contain origin of island, maximum colonization time
  # (usually island age), branching times and 0;
  # number of species should be no. branching times + 1
  # for stac = 7, brts will contain origin of island, maximum colonization time
  #  usually island age), branching times and 0;
  #  number of species should be no. branching times + 2
  # for stac = 8, brts will contain origin of island, maximum colonization time
  #  usually island age), minimum colonization time and 0; length = 4;
  #  number of species should be 1
  # for stac = 9, brts will contain origin of island, maximum colonization time
  #  usually island age), minimum colonization time and 0; length = 4;
  #  number of species should be 1
  S <- 0 * (stac == 0) + (stac == 1 || stac == 4 || stac == 5 || stac == 8 || stac == 9) +
    (length(brts) - 2) * (stac == 2) + (length(brts) - 1) * (stac == 3) +
    (length(brts) - 2) * (stac == 6) + (length(brts) - 1) * (stac == 7)
  S2 <- S - (stac == 1) - (stac == 3) - (stac == 4) - (stac == 7)
  loglik <- -lgamma(S2 + missnumspec + 1) +
    lgamma(S2 + 1) + lgamma(missnumspec + 1)
  if (min(pars1) < 0) {
    warning("One or more parameters are negative.")
    loglik <- -Inf
    return(loglik)
  }
  if ((ddep == 1 | ddep == 11) & ceiling(K) < (S + missnumspec)) {
    warning('The proposed value of K is incompatible with the number of species
          in the clade. Likelihood for this parameter set
          will be set to -Inf. \n')
    loglik <- -Inf
    return(loglik)
  }
  lac <- pars1[1]
  mu <- pars1[2]
  if(lac > 10^3 & missnumspec == 0 & length(pars1) == 5) {
    DAISIE_verbose_message(verbose, 3, 'High lambda detected; approximation used.')
    loglik <- DAISIE_loglik_high_lambda(pars1, -brts, stac)
  } else {
    # Only with ddmodel 11 do cladogenesis and colonization both stop at K, so
    # that a clade cannot have more than ceiling(K) species. With ddmodel 1 the
    # mainland species can recolonize and become endemic again by anagenesis
    # any number of times, so the state space must not be truncated at K.
    if (ddep == 11) {
      lx <- min(
        1 + max(missnumspec, ceiling(K)),
        DDD::roundn(pars2[1]) + missnumspec
      )
    } else {
      lx <- DDD::roundn(pars2[1]) + missnumspec
    }
    if(loglik > -Inf)
    {
      # in all cases we integrate from the origin of the island to the colonization event
      # (stac 2, 3, 4), the first branching point (stac = 6, 7), to the maximum colonization
      # time (stac = 1, 5, 8, 9) or to the present (stac = 0)
      probs <- rep(0,2 * lx + 1)
      probs[1] <- 1 - probability_of_init_presence #Q^k_n
      probs[lx + 1] <- probability_of_init_presence #Q^{M,k}_n
      k1 <- 0
      probs <- DAISIE_integrate(probs,brts[1:2],DAISIE_loglik_rhs,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
      cp <- checkprobs2(lv = 2 * lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
      if(stac == 0)
      {
        # for stac = 0, the integration was from the origin of the island until
        # the present so we can immediately evaluate the probability of no clade
        # being present and no immigrant species.
        loglik <- loglik + log(probs[1])
      } else
      {
        if (stac %in% c(1, 5:9) )
        {
          # for stac = 1, we now integrate from the maximum colonization time
          # (usually the island age + tiny time unit) until the present, where
          # we set all probabilities where the immigrant is already present to 0
          # and we evaluate the probability of the immigrant species being
          # present, but there can be missing species.
          # for stac = 5, we do exactly the same, but we evaluate the
          # probability of an endemic species being present alone.
          # for stac = 6 and 7, integration is from the maximum colonization
          # time until the first branching time. This is the same as we did for
          # stac = 1, 5.
          # for stac = 8 and 9, integration is from the maximum colonization
          # time until the minimum colonization time.
          # In all cases we are dealing with a maximum colonization time which
          # means that any colonization that took place before this maximum
          # colonization time (including presence in the non-oceanic scenario)
          # does not count and should be followed by another colonization.
          # To allow this we introduce more sets of equations.
          epss <- 1.01E-5 #We're taking the risk
          # The shortcut for a maximum colonization time equal to the island
          # age (else branch below) puts the initial probabilities in Q^0_n
          # and Q^{M,0}_n, so it counts a species that is present at the start
          # of a non-oceanic island as the colonist. That contradicts the
          # initialization of Q_{M,n} above and is exact only for an oceanic
          # island, so it is used only when probability_of_init_presence = 0.
          if (abs(brts[2] - brts[1]) >= epss || probability_of_init_presence > 0)
          {
            if(!is.list(CS_version)) CS_version <- as.list(CS_version)
            function_to_optimize <- CS_version$function_to_optimize
            if(is.null(function_to_optimize)) function_to_optimize <- 'DAISIE'
            if(function_to_optimize == 'DAISIE_approx')
            {
              probs2 <- rep(0, 4 * lx)
              probs2[(2 * lx + 1):(4 * lx)] <- probs[1:(2 * lx)]
              probs2[1:(2 * lx)] <- 0
              #probs2[1:(2 * lx)] <- probs[1:(2 * lx)]
              #probs2[(2 * lx + 1):(4 * lx)] <- 0
              probs <- probs2
              rm(probs2)
              probs <- DAISIE_integrate(probs,brts[2:3],DAISIE_loglik_rhs1,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
              cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
              if (stac %in% c(1, 5))
              {
                #loglik <- loglik + log(probs[(stac == 1) * lx + (stac == 5) + 1 + missnumspec])
                loglik <- loglik + log((missnumspec + 1) * probs[(stac == 1) * lx + (stac == 5) + 1 + missnumspec])
              } else if (stac %in% c(6, 7, 8, 9))
              {
                probs2 <- rep(0, 3 * lx)
                probs2[1:(lx - 1)] <- (1:(lx - 1)) * probs[2:lx]
                probs2[(lx + 1):(2 * lx - 1)] <- (1:(lx - 1)) * probs[(lx + 2):(2 * lx)]
                probs2[2 * lx + 1] <- probs[(lx + 1)]
                probs2[(2 * lx + 2):(3 * lx)] <- probs[(lx + 2):(2 * lx)]
                probs <- probs2
                rm(probs2)
                # stac 8/9 are integrated further below, for all branches
              }
            } else
            {
              lx1 <- lx
              lx2 <- lx
              probs2 <- rep(0,lx1 + 2 * lx1 * lx2)
              probs2[1:lx1] <- probs[(lx + 1):(2 * lx)]
              probs2[(lx1 + 1):(lx1 + lx1)] <- probs[1:lx]
              probs <- probs2
              rm(probs2)
              nndd <- nndivdep_CS(lx1 = lx1, lx2 = lx2, K = K, k = 0)
              if (length(pars1) > 7) {
                # time-dependent model: see DAISIE_loglik_rhs_time3()
                parslist <- c(pars1, 0, ddep)
              } else {
                parslist <- list(pars = pars1, k = 0, ddep = ddep, nndd = nndd,
                                 dd_recolonization = dd_recolonization)
              }
              probs <- DAISIE_integrate(probs,brts[2:3],DAISIE_loglik_rhs3,parslist,rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
              probs <- DAISIE_convert_2D_to_1D(probs, lx)
              if (stac %in% c(1, 5))
              {
                loglik <- loglik + log(probs[(stac == 1) * 2 * lx + 1 + missnumspec])
              }
            }
          } else
          { #max age equals island age
            probs2 <- rep(0, 4 * lx)
            probs2[1:(2 * lx)] <- probs[1:(2 * lx)]
            probs2[(2 * lx + 1):(4 * lx)] <- 0
            probs <- probs2
            rm(probs2)
            probs <- DAISIE_integrate(probs,brts[2:3],DAISIE_loglik_rhs1,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
            cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
            if (stac %in% c(1, 5))
            {
              loglik <- loglik + log((missnumspec + 1) * probs[(stac == 1) * lx + (stac == 5) + 1 + missnumspec])
            } else if (stac %in% c(6, 7, 8, 9))
            {
              probs2 <- rep(0, 3 * lx)
              probs2[1:(lx - 1)] <- (1:(lx - 1)) * probs[2:lx]
              probs2[(lx + 1):(2 * lx - 1)] <- (1:(lx - 1)) * probs[(lx + 2):(2 * lx)]
              probs2[2 * lx + 1] <- probs[(lx + 1)]
              probs2[(2 * lx + 2):(3 * lx)] <- probs[(lx + 2):(2 * lx)]
              probs <- probs2
              rm(probs2)
            }
          }
          if (stac %in% c(8, 9))
          {
            k1 <- 1
            probs <- DAISIE_integrate(probs,c(brts[3:4]),DAISIE_loglik_rhs2,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
            cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
            loglik <- loglik + log(probs[(stac == 8) * (2 * lx + 1) + (stac == 9) + missnumspec])
          }
        }
        else if (stac %in% c(2, 3, 4) )
        {
          # for stac = 2, 3, 4, integration is then from the colonization
          # event until the first branching time (stac = 2 and 3) or the present
          # (stac = 4). We add a set of equations for Q_M,n, the probability
          # that the process is compatible with the data, and speciation has not
          # happened; during this time immigration is not allowed because it
          # would alter the colonization time.
          t <- brts[2]
          gamvec <- divdepvec(
            lac_or_gam = "gam",
            pars1 = pars1,
            t = t,
            lx = lx,
            k1 = k1,
            ddep = ddep * (ddep == 11 | ddep == 21)
          )
          # colonization by the absent mainland species (gamvec[1:lx]) or
          # recolonization of the non-endemic present (not diversity dependent
          # unless dd_recolonization)
          recolvec <- get_recol_rate_per_capita(gam = pars1[4],
                                                gamvec = gamvec[2:(lx + 1)],
                                                dd_recolonization = dd_recolonization)
          probs[(2 * lx + 1):(3 * lx)] <- gamvec[1:lx] * probs[1:lx] +
            recolvec * probs[(lx + 1):(2 * lx)]
          probs[1:(2 * lx)] <- 0
          k1 <- 1
          probs <- DAISIE_integrate(probs,c(brts[2:3]),DAISIE_loglik_rhs2,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
          cp <- checkprobs2(lx,loglik,probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
          if (stac == 4)
            # if stac = 4, we're done and we take an element from Q_M,n
          {
            loglik <- loglik + log(probs[2 * lx + 1 + missnumspec])
          }
        }
        if (stac %in% c(2, 3, 6, 7) )
        {
          # at the first branching point all probabilities of states Q_M,n are
          # transferred to probabilities where only endemics are present. Then
          # go through the branching points.
          S1 <- length(brts) - 1
          startk <- 3
          if(S1 >= startk)
          {
            # Just before the first branching point probs holds Q^1_n, Q^{M,1}_n
            # and Q^1_{M,n}: one species (the colonist) is in the data. For
            # stac = 2 and 3, k1 was set to 1 at the colonization event; for
            # stac = 6 and 7, the quantities of the maximum colonization time
            # system were converted into these above, but k1 is still 0 there.
            k1 <- 1
            t <- brts[startk]
            lacvec <- divdepvec(
              lac_or_gam = "lac",
              pars1 = pars1,
              t = t,
              lx = lx,
              k1 = k1,
              ddep = ddep
            )
            #if(stac %in% c(2,3,6,7)) {
            probs2 <- rep(0, 2 * lx + 1)
            probs2[1:lx] <- lacvec[1:lx] * (probs[1:lx] + probs[(2 * lx + 1):(3 * lx)])
            probs2[(lx + 1):(2 * lx)] <- lacvec[2:(lx + 1)] * probs[(lx + 1):(2 * lx)]
            probs <- probs2
            rm(probs2)
            #} else { # stac in c(6,7)
            #  probs2 <- probs
            #  probs2[1:(lx - 1)] <- lacvec[2:lx] *
            #    ((1:(lx - 1)) * probs[2:lx] + probs[(2 * lx + 1):(3 * lx - 1)])
            #  #probs2[1:(lx - 1)] <- lacvec[2:lx] *
            #  #  ((1:(lx - 1)) * probs[2:lx] + probs[(lx + 1):(2 * lx - 1)])
            #  probs2[(lx + 1):(2 * lx - 1)] <- lacvec[3:(lx + 1)] * (1:(lx - 1)) *
            #    probs[(lx + 2):(2 * lx)]
            #  probs2[lx] <- 0
            #  probs2[2 * lx] <- 0
            #  probs <- probs2
            #  rm(probs2)
            #}
            #probs <- probs[-c((2 * lx + 2):(3 * lx))]
            #probs[2 * lx + 1] <- 0
            # After speciation, colonization is allowed again (re-immigration)
            # all probabilities of states with the immigrant present are set to
            # zero and all probabilities of states with endemics present are
            # transported to the state with the colonist present waiting for
            # speciation to happen. We also multiply by the (possibly diversity-
            # dependent) immigration rate.
            for (k in startk:S1)
            {
              k1 <- k - 1
              probs <- DAISIE_integrate(probs,brts[k:(k+1)],DAISIE_loglik_rhs,c(pars1,k1,ddep),rtol = reltolint,atol = abstolint,method = methode,dd_recolonization = dd_recolonization)
              cp <- checkprobs2(lx, loglik, probs, verbose); loglik <- cp[[1]]; probs <- cp[[2]]
              if(k < S1)
              {
                # speciation event
                t <- brts[k + 1]
                lacvec <- divdepvec(
                  lac_or_gam = "lac",
                  pars1 = pars1,
                  t = t,
                  lx = lx,
                  k1 = k1,
                  ddep = ddep
                )
                probs[1:(2 * lx)] <- c(lacvec[1:lx], lacvec[2:(lx + 1)]) *
                  probs[1:(2 * lx)]
              }
            }
          }
          # we evaluate the probability of the phylogeny with any missing species at the present without (stac = 2 or stac = 6) or with (stac = 3 or stac = 7) the immigrant species
          loglik <- loglik + log(probs[(stac %in% c(3, 7)) * lx + 1 + missnumspec])
        }
      }
    }
  }
  # The loglikelihood of each clade is printed (verbose >= 3) by
  # DAISIE_loglik_CS_assemble(), in the main process, also when the clades
  # are computed in parallel
  if (is.na(loglik)) {
    DAISIE_verbose_message(
      pars2[4], 3,
      "NA in loglik encountered for a clade with stac = ", stac,
      " and branching times ", paste(brts, collapse = ", "),
      ". Changing loglik to -Inf."
    )
    loglik <- -Inf
  }
  loglik <- as.numeric(loglik)
  return(loglik)
}

DAISIE_loglik_CS_choice <- function(
    pars1,
    pars2,
    datalist = NULL,
    brts,
    stac,
    missnumspec,
    methode = "odeint::runge_kutta_cash_karp54",
    CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
    abstolint = 1E-16,
    reltolint = 1E-10
)
{
  verbose <- pars2[4]
  if (CS_version[[1]] == 1) {
    loglik <- DAISIE_loglik(
      pars1 = pars1,
      pars2 = pars2,
      brts = brts,
      stac = stac,
      missnumspec = missnumspec,
      methode = methode,
      abstolint = abstolint,
      reltolint = reltolint,
      verbose = verbose,
      CS_version = CS_version
    )
  } else if (CS_version[[1]] == 2) {
    loglik <- DAISIE_loglik_integrate(
      pars1 = pars1,
      pars2 = pars2,
      brts = brts,
      stac = stac,
      missnumspec = missnumspec,
      methode = methode,
      CS_version = CS_version,
      abstolint = abstolint,
      reltolint = reltolint,
      verbose = verbose)
  } else if (CS_version[[1]] == 0) {
    loglik <- DAISIE_loglik_IW_M1(
      pars1 = pars1,
      pars2 = pars2,
      datalist = datalist,
      brts = brts,
      stac = stac,
      missnumspec = missnumspec,
      methode = methode,
      abstolint = abstolint,
      reltolint = reltolint,
      verbose = verbose,
      dd_recolonization = get_dd_recolonization(CS_version)
    )
  }
  return(loglik)
}

approximate_logp0 <- function(gamma, mu, t)
{
  logp0 <- -log(mu + gamma) + log(mu + gamma * exp(-(mu + gamma) * t))
  return(logp0)
}

# The first element of $branching_times is the island age, and all later
# times (colonization and branching times) must be younger. DAISIE_loglik_CS_M1
# sorts the times, so a colonization time older than the island would silently
# be treated as the island age.
check_branching_times_vs_island_age <- function(datalist) {
  island_age <- datalist[[1]]$island_age
  for (i in seq_len(length(datalist) - 1) + 1) {
    brts <- abs(as.numeric(datalist[[i]]$branching_times))
    if (length(brts) > 0 && max(brts) > island_age * (1 + 1e-8)) {
      stop(
        "The branching times of element ", i, " of the datalist (maximum ",
        max(brts), ") are older than the island age (", island_age, ")."
      )
    }
  }
  invisible(TRUE)
}

#' @name DAISIE_loglik_CS
#' @aliases DAISIE_loglik_all DAISIE_loglik_CS
#' @title Computes the loglikelihood of the DAISIE model with clade-specific
#' diversity-dependence given data and a set of model parameters
#' @description Computes the loglikelihood of the DAISIE model with clade-specific
#' diversity-dependence given colonization and branching times for lineages on
#' an island, and a set of model parameters. The output is a loglikelihood value
#' @inheritParams default_params_doc
#' @param pars1 Contains the model parameters: \cr \cr
#' \code{pars1[1]} corresponds to lambda^c (cladogenesis rate) \cr
#' \code{pars1[2]} corresponds to mu (extinction rate) \cr
#' \code{pars1[3]} corresponds to K (clade-level carrying capacity) \cr
#' \code{pars1[4]} corresponds to gamma (immigration rate) \cr
#' \code{pars1[5]} corresponds to lambda^a (anagenesis rate) \cr
#' \code{pars1[6]} corresponds to lambda^c (cladogenesis rate) for an optional
#' subset of the species \cr
#' \code{pars1[7]} corresponds to mu (extinction rate) for an optional subset of the species\cr
#' \code{pars1[8]} corresponds to K (clade-level carrying capacity) for an optional subset of the
#' species\cr
#' \code{pars1[9]} corresponds to gamma (immigration rate) for an optional subset of the species\cr
#' \code{pars1[10]} corresponds to lambda^a (anagenesis rate) for an optional subset of the species\cr
#' \code{pars1[11]} corresponds to p_f (fraction of mainland species that belongs to the second
#' subset of species\cr
#' The elements 6:10 and 11 are optional, that is, pars1
#' should either contain 5, 10 or 11 elements. If 10, then the fraction of
#' potential colonists of type 2 is computed from the data. If 11, then
#' pars1[11] is used, overruling any information in the data.\cr \cr
#' For the time-dependent model, in which the island area changes through time
#' (island ontogeny and/or sea level; \code{pars2[5]} is not \code{NA}),
#' pars1 contains 14 elements instead, and species of two types are not
#' possible: \cr \cr
#' \code{pars1[1]} to \code{pars1[5]} as above \cr
#' \code{pars1[6]} corresponds to d, the exponent of the area dependence of
#' cladogenesis (lambda^c * A^d) \cr
#' \code{pars1[7]} corresponds to x, the exponent of the area dependence of
#' extinction (mu * A^-x) \cr
#' \code{pars1[8]} to \code{pars1[14]} are the area parameters, in the order
#' of \code{\link{create_area_pars}()}: maximum area, current area,
#' proportional peak time, total island age, sea level amplitude, sea level
#' frequency and island gradient angle. \cr
#' The carrying capacity K is per unit area (K * A), the immigration and
#' anagenesis rates do not depend on area. The island age in the data must be
#' smaller than the total island age \code{pars1[11]} (for beta-function
#' ontogeny, because the area is zero at the end of the island's life).
#' @param pars2 Contains the model settings \cr \cr
#' \code{pars2[1]} corresponds to lx = length of ODE variable x \cr
#' \code{pars2[2]} corresponds to ddmodel = diversity-dependent model, model of diversity-dependence, which can be one
#' of\cr \cr
#' ddmodel = 0 : no diversity dependence \cr
#' ddmodel = 1 : linear dependence in speciation rate \cr
#' ddmodel = 11: linear dependence in speciation rate and in immigration rate \cr
#' ddmodel = 2 : exponential dependence in speciation rate\cr
#' ddmodel = 21: exponential dependence in speciation rate and in immigration rate\cr\cr
#' \code{pars2[3]} corresponds to cond = setting of conditioning\cr \cr
#' cond = 0 : conditioning on island age \cr
#' cond = 1 : conditioning on island age and non-extinction of the island biota \cr \cr
#' cond > 1 : conditioning on island age and having at least cond colonizations on the island \cr \cr
#' \code{pars2[4]} sets the level of output, as \code{verbose} in
#' \code{\link{DAISIE_ML}()}: with 3 or higher the loglikelihood of each
#' clade and of the island and notes on numerical problems are printed;
#' otherwise nothing is printed. \cr \cr
#' \code{pars2[5]} and \code{pars2[6]} are only used for the time-dependent
#' model and may be omitted (or \code{NA}) otherwise. \code{pars2[5]} is the
#' island ontogeny: 0 for constant area, 1 for beta-function ontogeny and 2 for triangular ontogeny (see
#' \code{\link{DAISIE_sim_time_dep}}); when it is not \code{NA}, pars1 must be
#' the 14-element vector described above. \code{pars2[6]} is the sea level:
#' 0 for constant sea level and 1 for sinusoidal sea level. The
#' time-dependent likelihood only implements \code{ddmodel = 11}.
#' @param datalist Data object containing information on colonization and
#' branching times. This object can be generated using the DAISIE_dataprep
#' function, which converts a user-specified data table into a data object, but
#' the object can of course also be entered directly. It is an R list object
#' with the following elements.\cr The first element of the list has two or
#' three components:
#' \cr \cr \code{$island_age} - the island age \cr
#' Then, depending on whether a distinction between types is made, we have:\cr
#' \code{$not_present} - the number of mainland lineages that are not present
#' on the island \cr
#' or:\cr
#' \code{$not_present_type1} - the number of mainland lineages of type 1 that are not present on the island \cr
#' \code{$not_present_type2} - the number of mainland lineages of type 2 that
#' are not present on the island \cr \cr
#' The remaining elements of the list
#' each contains information on a single colonist lineage on the island and has
#' 5 components:\cr \cr
#' \code{$colonist_name} - the name of the species or
#' clade that colonized the island \cr
#' \code{$branching_times} - island age and
#' stem age of the population/species in the case of Non-endemic,
#' Non-endemic_MaxAge and Endemic anagenetic species. For cladogenetic species
#' these should be island age and branching times of the radiation including
#' the stem age of the radiation.\cr
#' \code{$stac} - the status of the colonist \cr \cr
#' - Non_endemic_MaxAge: 1 \cr
#' - Endemic: 2 \cr
#' - Endemic&Non_Endemic: 3 \cr
#' - Non_Endemic: 4 \cr
#' - Endemic_Singleton_MaxAge: 5 \cr
#' - Endemic_Clade_MaxAge: 6 \cr
#' - Endemic&Non_Endemic_Clade_MaxAge: 7 \cr
#' - Non_endemic_MaxAge_MinAge: 8 \cr
#' - Endemic_Singleton_MaxAge_MinAge: 9 \cr
#' \code{$missing_species} - number of island species that were not sampled for
#' particular clade (only applicable for endemic clades) \cr
#' \code{$type1or2} - whether the colonist belongs to type 1 or type 2 \cr
#' @param methode Method of the ODE-solver. See package deSolve for details.
#' Default is "lsodes"
#' @param abstolint Absolute tolerance of the integration
#' @param reltolint Relative tolerance of the integration
#' @return The loglikelihood
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{DAISIE_ML}}, \code{\link{DAISIE_sim_cr}},
#' \code{\link{DAISIE_sim_time_dep}},
#' \code{\link{DAISIE_sim_cr_shift}}
#' @references Valente, L.M., A.B. Phillimore and R.S. Etienne (2015).
#' Equilibrium and non-equilibrium dynamics simultaneously operate in the
#' Galapagos islands. Ecology Letters 18: 844-852.
#' @keywords internal
#' @examples
#'
#' utils::data(Galapagos_datalist_2types)
#' pars1 <- c(0.195442017,0.087959583,Inf,0.002247364,0.873605049,
#'           3755.202241,8.909285094,14.99999923,0.002247364,0.873605049,0.163)
#' pars2 <- c(100,11,0,1)
#' DAISIE_loglik_all(pars1,pars2,Galapagos_datalist_2types)
#'
#' @export DAISIE_loglik_CS
#' @export DAISIE_loglik_all
DAISIE_loglik_CS <- DAISIE_loglik_all <- function(
    pars1,
    pars2,
    datalist,
    methode = "odeint::runge_kutta_cash_karp54",
    CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
    abstolint = 1E-16,
    reltolint = 1E-10) {
  return(DAISIE_loglik_CS_islands(pars1_list = list(pars1),
                                  pars2 = pars2,
                                  datalist_list = list(datalist),
                                  methode = methode,
                                  CS_version = CS_version,
                                  abstolint = abstolint,
                                  reltolint = reltolint))
}

# Loglikelihood of several islands (or archipelagos), each with its own
# parameters and data. The likelihoods of the clades of all islands are
# computed together, so that they can be distributed over parallel workers
# with the slowest ones first (see DAISIE_eval_units()).
DAISIE_loglik_CS_islands <- function(
    pars1_list,
    pars2,
    datalist_list,
    methode = "odeint::runge_kutta_cash_karp54",
    CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
    abstolint = 1E-16,
    reltolint = 1E-10,
    progress = FALSE) {
  plans <- vector("list", length(datalist_list))
  for (i in seq_along(datalist_list)) {
    plans[[i]] <- DAISIE_loglik_CS_plan(pars1 = pars1_list[[i]],
                                        pars2 = pars2,
                                        datalist = datalist_list[[i]],
                                        methode = methode,
                                        CS_version = CS_version,
                                        abstolint = abstolint,
                                        reltolint = reltolint)
  }
  n_units <- vapply(plans, function(plan) length(plan$units), integer(1))
  units <- unlist(lapply(plans, function(plan) plan$units), recursive = FALSE)
  unit_logliks <- DAISIE_eval_units(units, progress = progress)
  # A clade with likelihood zero makes the total likelihood zero; the serial
  # computation then stops and leaves the remaining units (also those of
  # other islands) uncomputed
  stops <- vapply(units, function(unit) isTRUE(unit$stop_if_minus_inf),
                  logical(1))
  last <- cumsum(n_units)
  if (any(unit_logliks[stops] == -Inf, na.rm = TRUE)) {
    for (i in seq_along(plans)) {
      if (is.null(plans[[i]]$result) && !is.null(plans[[i]]$n_p0) &&
          !identical(plans[[i]]$model, "DAISIE_DE")) {
        idx <- seq_len(n_units[i]) + last[i] - n_units[i]
        DAISIE_print_clade_logliks(
          plans[[i]], unit_logliks[idx][-seq_len(plans[[i]]$n_p0)])
      }
    }
    return(-Inf)
  }
  loglik <- 0
  for (i in seq_along(plans)) {
    idx <- seq_len(n_units[i]) + last[i] - n_units[i]
    loglik <- loglik + DAISIE_loglik_CS_assemble(plans[[i]], unit_logliks[idx])
  }
  return(loglik)
}

# Prepares the computation of the loglikelihood of an island: checks the
# input and lists the terms (units) that need to be computed: the
# probability that a mainland lineage has no descendants on the island
# (logp0, one for each type of species) and the likelihoods of the clades,
# where identical clades are computed only once. The loglikelihood is
# obtained by DAISIE_loglik_CS_assemble() from the values of the units. If
# the loglikelihood is known without computing anything, it is in
# $result.
DAISIE_loglik_CS_plan <- function(
    pars1,
    pars2,
    datalist,
    methode = "odeint::runge_kutta_cash_karp54",
    CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
    abstolint = 1E-16,
    reltolint = 1E-10) {

  check_CS_version(CS_version)
  if (length(CS_version) > 1) {
    if (length(CS_version$function_to_optimize) > 0) {
      if( CS_version$function_to_optimize == 'DAISIE_DE') {
        sampling <- CS_version_sampling(CS_version)
        return(DAISIE_DE_loglik_CS_plan(pars1 = pars1,
                                        pars2 = pars2,
                                        datalist = datalist,
                                        methode = methode,
                                        abstolint = abstolint,
                                        reltolint = reltolint,
                                        equal_extinction = TRUE,
                                        sampling = sampling,
                                        n_method = DAISIE_DE_n_method(
                                          sampling = sampling,
                                          n_method = CS_version$n_method)))
      }
    }
  }
  check_branching_times_vs_island_age(datalist)
  # The time-dependent model needs both the 14 parameters in pars1 and the
  # island ontogeny and sea level in pars2[5:6]; see the documentation of
  # pars1 and pars2.
  if (length(pars1) == 14 && (is.na(pars2[5]) || is.na(pars2[6]))) {
    stop(
      "For the time-dependent model (pars1 with 14 elements) pars2[5] ",
      "(island ontogeny) and pars2[6] (sea level) must be specified."
    )
  }
  if (length(pars1) != 14 && !is.na(pars2[5])) {
    stop(
      "For the time-dependent model (pars2[5] is not NA) pars1 must have 14 ",
      "elements: 7 model parameters and 7 area parameters."
    )
  }
  if (length(pars1) == 14) {
    if (datalist[[1]]$island_age > pars1[11]) {
      stop(
        "The island age in the area parameters is inconsistent with the island
        data."
      )
    }
    if (isTRUE(pars2[5] == 1)) {
      # beta-function ontogeny: the peak parameter is fitted such that the area
      # at the island age equals the current area
      if (datalist[[1]]$island_age >= pars1[11]) {
        stop(
          "With beta-function island ontogeny the island age (",
          datalist[[1]]$island_age, ") must be smaller than the total island ",
          "age in the area parameters (", pars1[11], "): the area at the end ",
          "of the island's life is zero and cannot equal a positive current ",
          "area."
        )
      }
      peak <- calc_peak(
        total_time = datalist[[1]]$island_age,
        area_pars = create_area_pars(
          max_area = pars1[8],
          current_area = pars1[9],
          proportional_peak_t = pars1[10],
          total_island_age = pars1[11],
          sea_level_amplitude = pars1[12],
          sea_level_frequency = pars1[13],
          island_gradient_angle = pars1[14]
        )
      )
    } else if (isTRUE(pars2[5] == 2)) {
      # triangular ontogeny: the peak must be after the island's birth (the
      # area grows from 0 with slope max_area / proportional_peak_t, which
      # is not defined for proportional_peak_t = 0) and before the present,
      # and the area today cannot be larger than the peak area. Same checks
      # as in DAISIE_ML_time() and DAISIE_sim_time_dep().
      if (!(pars1[10] > 0) ||
          datalist[[1]]$island_age <= pars1[10] * pars1[11]) {
        stop("With triangular island ontogeny the peak (proportional_peak_t * ",
             "total_island_age) must be after 0 and before the present (the ",
             "island age in the data).")
      }
      if (pars1[9] > pars1[8]) {
        stop("With triangular island ontogeny the current area cannot be ",
             "larger than the maximum area.")
      }
      peak <- 1
    } else {
      # the peak is only used by the beta-function ontogeny; a finite
      # placeholder keeps the checks on pars1 (e.g. min(pars1) < 0) working
      peak <- 1
    }
    pars1 <- c(
      pars1,
      island_ontogeny = pars2[5],
      sea_level = pars2[6],
      datalist[[1]]$island_age,
      peak
    )
  }
  pars1 <- as.numeric(pars1)
  plan <- list(model = "DAISIE", pars1 = pars1, pars2 = pars2, cond = pars2[3])
  p0_unit <- function(pars) {
    list(fun = "CS",
         args = list(pars1 = pars,
                     pars2 = pars2,
                     brts = datalist[[1]]$island_age,
                     stac = 0,
                     missnumspec = 0,
                     methode = methode,
                     CS_version = CS_version,
                     abstolint = abstolint,
                     reltolint = reltolint),
         key = paste("p0", datalist[[1]]$island_age))
  }
  if (length(pars1) == 6) {
    endpars1 <- 6
  } else {
    endpars1 <- 5
  }
  if(length(pars1) %in% c(5,6) | !is.na(pars2[5])) {
    if(!is.na(pars2[5]))
    {
      endpars1 <- length(pars1)
    }
    plan$two_types <- FALSE
    p0_units <- list(p0_unit(pars1))
    if (is.null(datalist[[1]]$not_present)) {
      plan$not_present <- datalist[[1]]$not_present_type1 +
        datalist[[1]]$not_present_type2
    } else {
      plan$not_present <- datalist[[1]]$not_present
    }
    plan$numimm <- plan$not_present + length(datalist) - 1
    if (length(datalist) > 1) {
      for (i in 2:length(datalist)) {
        datalist[[i]]$type1or2 <- 1
      }
    }
  } else {
    plan$two_types <- TRUE
    numimm <- datalist[[1]]$not_present_type1 +
      datalist[[1]]$not_present_type2 + length(datalist) - 1
    numimm_type2 <- length(
      which(unlist(datalist)[which(names(unlist(datalist)) == "type1or2")] == 2)
    )
    numimm_type1 <- length(datalist) - 1 - numimm_type2

    if (is.na(pars1[11]) == FALSE && length(pars1) == 11) {
      if (pars1[11] < numimm_type2 / numimm |
          pars1[11] > (1 - numimm_type1 / numimm)) {
        plan$result <- -Inf
        return(plan)
      }
      datalist[[1]]$not_present_type2 <- max(
        0,
        round(pars1[11] * numimm) - numimm_type2
      )
      datalist[[1]]$not_present_type1 <- numimm - (length(datalist) - 1) -
        datalist[[1]]$not_present_type2
    }
    plan$not_present_type1 <- datalist[[1]]$not_present_type1
    plan$not_present_type2 <- datalist[[1]]$not_present_type2
    plan$numimm_type1 <- numimm_type1
    plan$numimm_type2 <- numimm_type2
    p0_units <- list(p0_unit(pars1[1:5]), p0_unit(pars1[6:10]))
  }

  # Clades: identical clades (same status, branching times, number of
  # missing species and type, and, for the IW model with recolonization, the
  # same colonization history) have the same likelihood, which is computed
  # only once.
  clade_units <- list()
  plan$clade_unit <- integer(0)
  if (length(datalist) > 1) {
    fields <- c("stac", "branching_times", "missing_species", "type1or2")
    if (CS_version[[1]] == 0) {
      fields <- c(fields, "all_colonisations")
    }
    keys <- vapply(datalist[-1], DAISIE_clade_key, character(1),
                   fields = fields)
    first <- DAISIE_first_occurrence(keys)
    unique_clades <- which(first == seq_along(first))
    plan$clade_unit <- match(first, unique_clades)
    clade_units <- lapply(unique_clades, function(j) {
      clade <- datalist[[j + 1]]
      if (clade$type1or2 == 1) {
        pars <- pars1[1:endpars1]
      } else {
        pars <- pars1[6:10]
      }
      list(fun = "CS",
           args = list(pars1 = pars,
                       pars2 = pars2,
                       datalist = clade,
                       brts = clade$branching_times,
                       stac = clade$stac,
                       missnumspec = clade$missing_species,
                       methode = methode,
                       CS_version = CS_version,
                       abstolint = abstolint,
                       reltolint = reltolint),
           key = keys[j],
           stop_if_minus_inf = TRUE)
    })
  }
  plan$n_p0 <- length(p0_units)
  plan$units <- c(p0_units, clade_units)
  return(plan)
}

# Computes the loglikelihood of an island from the values of the units of
# its plan (see DAISIE_loglik_CS_plan())
DAISIE_loglik_CS_assemble <- function(plan, unit_logliks) {
  if (!is.null(plan$result)) {
    return(plan$result)
  }
  if (identical(plan$model, "DAISIE_DE")) {
    return(DAISIE_DE_loglik_CS_assemble(plan, unit_logliks))
  }
  pars1 <- plan$pars1
  cond <- plan$cond
  if (!plan$two_types) {
    logp0 <- unit_logliks[1]
    if (pars1[4] == 0) {
      # without immigration a mainland lineage is never on the island
      logp0 <- 0
    } else {
      if(logp0 >= 0 & pars1[2]/pars1[1] > 100)
      {
        logp0 <- approximate_logp0(gamma = pars1[4],
                                   mu = pars1[2],
                                   t = plan$units[[1]]$args$brts)
      }
      if(logp0 >= 0)
      {
        DAISIE_verbose_message(
          plan$pars2[4], 3,
          'Positive values of loglik encountered without possibility for ',
          'approximation. Setting loglik to -Inf.')
        loglik <- -Inf
        DAISIE_print_island_loglik(plan, loglik)
        return(loglik)
      }
    }
    loglik <- plan$not_present * logp0
    logcond <- logcondprob(numcolmin = cond, numimm = plan$numimm, logp0 = logp0,
                           verbose = plan$pars2[4])
    impossible <- DAISIE_impossible_under_cond(
      cond = cond,
      n_type1 = plan$numimm - plan$not_present,
      logcond = logcond)
  } else {
    island_age <- plan$units[[1]]$args$brts
    logp0_type1 <- unit_logliks[1]
    if (pars1[4] == 0) {
      logp0_type1 <- 0
    } else if(logp0_type1 >= 0 & pars1[2]/pars1[1] > 100)
    {
      logp0_type1 <- approximate_logp0(gamma = pars1[4], mu = pars1[2], t = island_age)
    }
    logp0_type2 <- unit_logliks[2]
    if (pars1[9] == 0) {
      logp0_type2 <- 0
    } else if(logp0_type2 >= 0 & pars1[7]/pars1[6] > 100)
    {
      logp0_type2 <- approximate_logp0(gamma = pars1[9], mu = pars1[7], t = island_age)
    }
    loglik <- plan$not_present_type1 * logp0_type1 +
      plan$not_present_type2 * logp0_type2
    logcond <- logcondprob(numcolmin = cond,
                           numimm = c(plan$not_present_type1 + plan$numimm_type1,
                                      plan$not_present_type2 + plan$numimm_type2),
                           logp0 = c(logp0_type1,logp0_type2),
                           verbose = plan$pars2[4])
    impossible <- DAISIE_impossible_under_cond(
      cond = cond,
      n_type1 = plan$numimm_type1,
      n_type2 = plan$numimm_type2,
      logcond = logcond)
  }
  if (impossible) {
    return(-Inf)
  }
  loglik <- loglik - logcond

  clade_logliks <- unit_logliks[-seq_len(plan$n_p0)]
  DAISIE_print_clade_logliks(plan, clade_logliks)
  if (any(clade_logliks == -Inf, na.rm = TRUE)) {
    loglik <- -Inf
  } else {
    for (i in seq_along(plan$clade_unit)) {
      loglik <- loglik + clade_logliks[plan$clade_unit[i]]
    }
  }
  DAISIE_print_island_loglik(plan, loglik)
  return(loglik)
}

# The loglikelihood of each clade of an island (verbose >= 3), from the
# values of the units of its plan (see DAISIE_loglik_CS_plan()); clades that
# were not computed (the serial computation stops at the first clade with
# loglikelihood -Inf) are not printed
DAISIE_print_clade_logliks <- function(plan, clade_logliks) {
  if (!isTRUE(plan$pars2[4] >= 3)) {
    return(invisible(NULL))
  }
  clade_units <- plan$units[-seq_len(plan$n_p0)]
  for (i in seq_along(plan$clade_unit)) {
    j <- plan$clade_unit[i]
    if (is.na(clade_logliks[j])) next
    args <- clade_units[[j]]$args
    pars <- args$pars1
    if (length(pars) > 11) {
      # time-dependent model: the 7 model parameters
      pars <- pars[1:7]
    }
    print_parameters_and_loglik(pars = c(args$stac, pars),
                                loglik = clade_logliks[j],
                                verbose = plan$pars2[4],
                                type = 'clade_loglik')
  }
  invisible(NULL)
}

# The loglikelihood of an island with its parameters (verbose >= 3)
DAISIE_print_island_loglik <- function(plan, loglik) {
  if (!isTRUE(plan$pars2[4] >= 3)) {
    return(invisible(NULL))
  }
  pars1 <- plan$pars1
  if (length(pars1) %in% c(5, 6)) {
    parnames <- c("lambda^c", "mu", "K", "gamma", "lambda^a",
                  "prob_init_pres")[seq_along(pars1)]
  } else if (length(pars1) == 11) {
    parnames <- c("lambda^c", "mu", "K", "gamma", "lambda^a", "lambda^c2",
                  "mu2", "K2", "gamma2", "lambda^a2", "prop_type2")
  } else {
    # time-dependent model: the 7 model parameters (the area parameters
    # follow in pars1)
    pars1 <- pars1[1:7]
    parnames <- c("lambda^c", "mu", "K", "gamma", "lambda^a", "d", "x")
  }
  print_parameters_and_loglik(pars = pars1,
                              loglik = loglik,
                              verbose = plan$pars2[4],
                              parnames = parnames,
                              type = 'island_loglik')
  invisible(NULL)
}

print_parameters_and_loglik <- function(pars,
                                        loglik,
                                        verbose,
                                        parnames = c("lambda^c", "mu", "K", "gamma", "lambda^a"),
                                        type = 'island_loglik',
                                        distance_dep = NULL)
{
  min_level <- if (type %in% c('clade_loglik', 'island_loglik')) 3 else 0
  if (isTRUE(verbose >= min_level)) {
    if(type == 'clade_loglik') {
      s1a <- sprintf("Status of colonist: %d", pars[1])
      s1b <- sprintf("Parameters:")
      s1 <- paste(s1a, s1b, sep = ', ')
      s2 <- paste(sprintf("%f", pars[-1]), collapse = ', ')
      s12 <- paste(s1, s2, collapse = ' ')
      s3 <- paste(sprintf("Loglikelihood: %f", loglik), collapse = '')
      message(paste(s12, s3, sep = ', '))
    } else {
      if(type == 'global_ML') {
        s1 <- s1output(pars, distance_dep)
        s3 <- sprintf("Maximum Loglikelihood: %f", loglik)
        message(paste(s1, s3, sep = '\n'))
      } else {
        if(is.null(ncol(pars))) {
          lpars <- length(pars)
        } else {
          lpars <- ncol(pars)
        }
        if(lpars != length(parnames))
        {
          # the parameters are printed without names (this does not happen
          # in DAISIE itself)
          parnames <- paste0("par", seq_len(lpars))
        }
        if(type == 'island_ML') {
          DAISIE_ml_print_estimates(parnames = parnames, pars = pars,
                                    loglik = loglik, verbose = verbose)
        } else {
          if(type == 'multiple_island_ML') {
            pars <- as.matrix(pars)
            s2 <- vapply(seq_len(nrow(pars)), function(i) {
              paste0("Island ", i, ": ",
                     DAISIE_format_pars(parnames, pars[i, ]))
            }, character(1))
            message(paste(c("Maximum likelihood parameter estimates:", s2,
                            paste0("Maximum loglikelihood: ",
                                   format(loglik, digits = 10))),
                          collapse = '\n'))
          } else {
            if(type == 'island_loglik') {
              message("Island: ", DAISIE_format_pars(parnames, pars),
                      ", Loglikelihood: ", format(loglik, digits = 10))
            } else {
              stop('Type of printing output unknown')
            }
          }
        }
      }
    }
  }
}

s1output <- function(MLpars1,distance_dep)
{
  s1 <- switch(distance_dep,
               power = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ %f\n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               sigmoidal_col = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ %f\n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * (1 - (d/%f)^%f / (1 + (d/%f)^%f )\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[11],MLpars1[8],MLpars1[11],MLpars1[8],MLpars1[9],MLpars1[10]),
               sigmoidal_ana = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ %f\n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * (d/%f)^%f / (1 + (d/%f)^%f )\n',MLpars1[1],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[11],MLpars1[10],MLpars1[11],MLpars1[10]),
               sigmoidal_clado = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * (d/%f)^%f / (1 + (d/%f)^%f )\n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[11],MLpars1[2],MLpars1[11],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               sigmoidal_col_ana = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ %f\n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * (1 - (d/%f)^%f / (1 + (d/%f)^%f )\n
               lambda_a = %f * (d/%f)^%f / (1 + (d/%f)^%f )\n',MLpars1[1],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[11],MLpars1[8],MLpars1[11],MLpars1[8],MLpars1[9],MLpars1[12],MLpars1[10],MLpars1[12],MLpars1[10]),
               area_additive_clado = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ %f * d^ %f \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ (%f + %f * log(d)) \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado0 = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ (%f + %f * log(d)) \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado1 = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ (%f + d/%f)) \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado2 = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ (%f + d/(d + %f)) \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado3 = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * (A + d/%f)^ %f\n \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[11],MLpars1[2],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10]),
               area_interactive_clado4 = sprintf('Maximum likelihood parameter estimates:\n
               lambda_c = %f * A^ (%f * d/(d + %f)) \n
               mu = %f * A^ -%f\n
               K = %f * A^ %f\n
               M * gamma = %f * d^ -%f\n
               lambda_a = %f * d^ %f\n',MLpars1[1],MLpars1[2],MLpars1[11],MLpars1[3],MLpars1[4],MLpars1[5],MLpars1[6],MLpars1[7],MLpars1[8],MLpars1[9],MLpars1[10])
  )
  return(s1)
}

DAISIE_integrate <- function(initprobs,
                             tvec,
                             rhs_func,
                             pars,
                             rtol,
                             atol,
                             method,
                             dd_recolonization = FALSE) {
  if (tvec[1] == tvec[2]) {
    # Nothing to integrate: the solution at the end of the interval is the
    # initial state. This happens when a colonization takes place at the
    # island age (e.g. the maximum colonization time equals the island age).
    # deSolve::ode(method = "ode45") must not be called with a zero-length
    # interval: it then uses hmax = .Machine$double.xmax and evaluates the
    # right-hand side at absurd times (t ~ 1e307), which makes the state
    # overflow to Inf/NaN unless the derivative happens to be exactly 0.
    return(initprobs)
  }
  if (length(pars) <= 7) {
    return(DAISIE_integrate_const(
      initprobs,
      tvec,
      rhs_func,
      pars,
      rtol,
      atol,
      method,
      dd_recolonization = dd_recolonization)
    )
  } else {
    return(DAISIE_integrate_time(
      initprobs,
      tvec,
      rhs_func,
      pars,
      rtol,
      atol,
      method,
      dd_recolonization = dd_recolonization)
    )
  }
}

DAISIE_integrate_const <- function(initprobs,tvec,rhs_func,pars,rtol,atol,method,
                                   dd_recolonization = FALSE)
{
  # During code coverage, 'function_as_text' may become:
  #
  # if (TRUE) {
  #   covr::count("DAISIE_loglik_CS.R:58:3:58:25:3:25:4657:4657")
  #   lx <- (length(x) - 1)/2
  # }
  #
  # It is the 'lx <- [something]' part that we are interested in
  #
  # Use a regular expression to extract if the part that we are interested
  # in is present
  function_as_text <- as.character(body(rhs_func)[2])
  do_fun_1 <- grepl(pattern = "rhs <- 0", x = function_as_text)
  do_fun_2 <- grepl(pattern = "rhs <- 1", x = function_as_text)
  do_fun_3 <- grepl(pattern = "rhs <- 2", x = function_as_text)
  do_fun_4 <- grepl(pattern = "rhs <- 3", x = function_as_text)

  if (do_fun_1)
  {
    lx <- (length(initprobs) - 1)/2
    parsvec <- c(DAISIE_loglik_rhs_precomp(pars, lx, dd_recolonization))
    y <- DAISIE_ode_cs(
      initprobs,
      tvec,
      parsvec,
      atol,
      rtol,
      method,
      runmod = "daisie_runmod"
    )
  } else if (do_fun_2)
  {
    lx <- (length(initprobs))/4
    parsvec <- c(DAISIE_loglik_rhs_precomp(pars, lx, dd_recolonization))
    y <- DAISIE_ode_cs(initprobs,
                       tvec,
                       parsvec,
                       atol,
                       rtol,
                       method,
                       runmod = "daisie_runmod1")

  } else if (do_fun_3)
  {
    lx <- (length(initprobs))/3
    parsvec <- c(DAISIE_loglik_rhs_precomp(pars, lx, dd_recolonization))
    y <- DAISIE_ode_cs(initprobs,
                       tvec,
                       parsvec,
                       atol,
                       rtol,
                       method,
                       runmod = "daisie_runmod2")
  } else if (do_fun_4)
  {
    if (is.list(pars)) pars$dd_recolonization <- dd_recolonization
    parsvec <- DAISIE_loglik_rhs_precomp2(pars)
    y <- DAISIE_ode_cs(initprobs,
                       tvec,
                       parsvec,
                       atol,
                       rtol,
                       method,
                       runmod = "daisie_runmod3")
  } else
  {
    stop(
      "The integrand function is written incorrectly. ",
      "Value of 'function_as_text':", function_as_text
    )
  }
  return(y)
}

# replacement for DAISIE_ode_FORTRAN
# returns striped deSolve result
DAISIE_ode_cs <- function(
    initprobs,
    tvec,
    parsvec,
    atol,
    rtol,
    methode,
    runmod = "daisie_runmod") {
  N <- length(initprobs)
  kk <- parsvec[length(parsvec)]
  if (runmod == "daisie_runmod") {
    lx <- (N - 1) / 2
    rhs_func <- DAISIE_loglik_rhs
  } else if (runmod == "daisie_runmod1")
  {
    lx <- N / 4
    rhs_func <- DAISIE_loglik_rhs1
  } else if (runmod == "daisie_runmod2") {
    lx <- N / 3
    rhs_func <- DAISIE_loglik_rhs2
  } else if (runmod == "daisie_runmod3") {
    rhs_func <- DAISIE_loglik_rhs3
    lx <- -1/4 + 1/4 * sqrt(1 + 8 * N)
    kk <- 0
  }
  if (startsWith(methode, "odeint")) {
    if(runmod == "daisie_runmod3") {
      parsvec <- c(unlist(parsvec), kk)
      parsvec <- parsvec[-c(1:2)]
      kk <- lx
    }
    probs <- .Call("daisie_odeint_cs", runmod, initprobs, tvec, lx, kk, parsvec[-length(parsvec)], methode, atol, rtol)
  } else if (startsWith(methode, "deSolve_R::")) {
    methode <- substring(methode,12)
    y <- DAISIE_ode(y = initprobs,
                      times = tvec,
                      func = rhs_func,
                      parms = parsvec,
                      atol = atol,
                      rtol = rtol,
                      method = methode)[,1:(N + 1)]
    probs <- y[-1,-1]
  } else {
    if(runmod == "daisie_runmod3") {
      parsvec <- c(unlist(parsvec), kk)
      parsvec <- parsvec[-c(1:2)]
      kk <- lx
      initmod <- "daisie_initmod3"
    } else
    {
      initmod <- "daisie_initmod"
    }
    y <- DAISIE_ode(y = initprobs, parms = c(lx + 0.,kk + 0.), rpar = parsvec[-length(parsvec)],
                      times = tvec, func = runmod, initfunc = initmod,
                      ynames = c("SV"), dimens = N + 2, nout = 1, outnames = c("Sum"),
                      dllname = "DAISIE",atol = atol, rtol = rtol, method = methode)[,1:(N + 1)]
    probs <- y[-1,-1]  # strip 1st row and 1st column
  }
  return(probs)
}

# left in to cover the case this function is called from outside DAISIE_loglik_CS.R
DAISIE_ode_FORTRAN <- function(
    initprobs,
    tvec,
    parsvec,
    atol,
    rtol,
    methode,
    runmod = "daisie_runmod") {
  N <- length(initprobs)
  kk <- parsvec[length(parsvec)]
  if (runmod == "daisie_runmod") {
    lx <- (N - 1) / 2
  } else if (runmod == "daisie_runmod1") {
    lx <- N / 4
  } else if (runmod == "daisie_runmod2") {
    lx <- N / 3
  }
  probs <- DAISIE_ode(y = initprobs, parms = c(lx + 0.,kk + 0.), rpar = parsvec[-length(parsvec)],
                        times = tvec, func = runmod, initfunc = "daisie_initmod",
                        ynames = c("SV"), dimens = N + 2, nout = 1, outnames = c("Sum"),
                        dllname = "DAISIE",atol = atol, rtol = rtol, method = methode)[,1:(N + 1)]
  return(probs)
}

# TRUE if the likelihood is zero because of the conditioning (cond, see
# logcondprob()): the conditioning event is impossible (logcond = -Inf, e.g.
# without immigration), or the data are impossible under it (fewer observed
# colonists than cond, or, with two types of species, which is conditioned on
# at least one colonist of each type, none of one of the types).
DAISIE_impossible_under_cond <- function(cond, n_type1, n_type2 = NULL, logcond) {
  if (identical(logcond, -Inf)) {
    return(TRUE)
  }
  if (cond < 1) {
    return(FALSE)
  }
  if (is.null(n_type2)) {
    return(n_type1 < cond)
  }
  return(n_type1 == 0 || n_type2 == 0 || n_type1 + n_type2 < max(cond, 2))
}

logcondprob <- function(numcolmin, numimm, logp0, fac = 2, verbose = 0) {
  if(numcolmin > sum(numimm)) {
    stop('The minimum number of colonizations cannot be smaller than the number of immigrants.')
  }
  maxi <- min(sum(numimm),fac * numcolmin)
  logcond <- 0
  if(numcolmin >= 1) {
    # Without immigration (of one of the types) the conditioning event is
    # impossible
    if (any(logp0 == 0)) {
      return(-Inf)
    }
    if(numcolmin == 1 && length(logp0) == 2) {
      DAISIE_verbose_message(
        verbose, 3,
        'With two types, conditioning on at least one colonization ',
        'implies at least two colonizations. Therefore, the minimum ',
        'number of colonizations is changed to 2.')
      numcolmin <- 2
    }
    lognotp0 <- rep(NA,length(logp0))
    for(i in 1:length(logp0))
    {
      if(exp(logp0[i]) == 1 & logp0[i] < 0)
      {
        lognotp0[i] <- log(-logp0[i])
      } else
      {
        lognotp0[i] <- log1p(-exp(logp0[i]))
      }
    }
    logpc <- matrix(0,nrow = maxi + 1,ncol = length(logp0))
    for(i in 0:maxi) {
      logpc[i + 1,] <- lgamma(numimm + 1) - lgamma(i + 1) - lgamma(numimm - i + 1) +
        (numimm - i) * logp0 + i * lognotp0
    }
    pc <- exp(logpc)
    if(length(logp0) == 2) {
      condprob <- pc[1,1] + pc[1,2] - pc[1,1] * pc[1,2]
      if(numcolmin > 2) {
        for(i in 2:(numcolmin - 1)) {
          condprob <- condprob + sum(pc[2:i,1] * pc[i:2,2])
        }
      }
      if(condprob >= 1) {
        logcond <- log(sum(pc[2:numcolmin,1] * pc[numcolmin:2,2]))
        DAISIE_verbose_message(verbose, 3, 'A simple approximation of logcond must be made. Results may be unreliable.')
      } else {
        logcond <- log1p(-condprob)
      }
    } else {
      if(sum(pc) >= 1) {
        logcond <- log(sum(pc[(numcolmin + 1):(maxi + 1)]))
        DAISIE_verbose_message(verbose, 3, 'An approximation of logcond must be made. Results may be unreliable.')
      } else {
        logcond <- log1p(-sum(pc[-((numcolmin + 1):(maxi + 1))]))
      }
    }
  }
  return(logcond)
}

#' @name DAISIE_logp0
#' @title Computes the log probability of no species present under the DAISIE
#' model with clade-specific diversity-dependence
#' @description Computes the log probability of no species present under the DAISIE
#' model with clade-specific diversity-dependence. The output is a log value.
#' @inheritParams default_params_doc
#' @param pars2 Contains the model settings \cr \cr
#' \code{pars2[1]} corresponds to lx = length of ODE variable x \cr
#' \code{pars2[2]} corresponds to ddmodel = diversity-dependent model, model of diversity-dependence, which can be one
#' of\cr \cr
#' ddmodel = 0 : no diversity dependence \cr
#' ddmodel = 1 : linear dependence in speciation rate \cr
#' ddmodel = 11: linear dependence in speciation rate and in immigration rate \cr
#' ddmodel = 2 : exponential dependence in speciation rate\cr
#' ddmodel = 21: exponential dependence in speciation rate and in immigration rate\cr\cr
#' @param island_age the island age \cr
#' @return The logarithm of the probability
#' @author Rampal S. Etienne & Bart Haegeman
#' @keywords internal
#' @export DAISIE_logp0
DAISIE_logp0 <- function(pars1,
                         pars2,
                         island_age,
                         methode = "odeint::runge_kutta_cash_karp54",
                         CS_version = list(model = 1, function_to_optimize = 'DAISIE', sampling = 'n'),
                         abstolint = 1E-16,
                         reltolint = 1E-10) {
  logp0 <- DAISIE_loglik_CS_choice(
    pars1 = pars1,
    pars2 = pars2,
    brts = island_age,
    stac = 0,
    missnumspec = 0,
    methode = methode,
    CS_version = CS_version,
    abstolint = abstolint,
    reltolint = reltolint)
  if(logp0 >= 0 & pars1[2]/pars1[1] > 100)
  {
    logp0 <- approximate_logp0(gamma = pars1[4],
                               mu = pars1[2],
                               t = island_age)
  }
  return(logp0)
}
