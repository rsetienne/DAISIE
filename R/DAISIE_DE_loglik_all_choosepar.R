DAISIE_DE_loglik_all_choosepar <- function(trparsopt,
                                           trparsfix,
                                           idparsopt,
                                           idparsfix,
                                           idparsnoshift,
                                           idparseq,
                                           pars2,
                                           datalist,
                                           methode = "odeint::runge_kutta_cash_karp54",
                                           CS_version = list(model = 1,
                                                             function_to_optimize = 'DAISIE_DE',
                                                             sampling = 'n'),
                                           abstolint = 1E-15,
                                           reltolint = 1E-15,
                                           equal_extinction = TRUE) {
  sampling <- CS_version_sampling(CS_version)
  n_method <- DAISIE_DE_n_method(sampling = sampling,
                                 n_method = CS_version$n_method)
  if (sum(idparsnoshift == (6:10)) != 5) {
    trpars1 <- rep(0,10)
  } else {
    trpars1 <- rep(0,5)
  }
  trpars1[idparsopt] <- trparsopt
  if (length(idparsfix) != 0) {
    trpars1[idparsfix] <- trparsfix
  }
  if (sum(idparsnoshift == (6:10)) != 5) {
    trpars1[idparsnoshift] <- trpars1[idparsnoshift - 5]
  }
  if (max(trpars1) > 1 | min(trpars1) < 0) {
    loglik <- -Inf
  } else {
    pars1 <- trpars1/(1 - trpars1)
    if (equal_extinction) {
      pars1[3] <- pars1[2]
      if (length(pars1) > 5) pars1[8] <- pars1[7]
    }
    if (min(pars1) < 0) {
      loglik <- -Inf
    } else {
      # The n-sampling methods report with a message when they switch to
      # another method; such notes are output of level 3
      notes <- if (isTRUE(pars2[4] >= 3)) identity else suppressMessages
      loglik <- DAISIE_loglik_for_optimizer(notes(DAISIE_DE_loglik_CS(pars1 = pars1,
                                    pars2 = pars2,
                                    datalist = datalist,
                                    methode = methode,
                                    abstolint,
                                    reltolint,
                                    equal_extinction = equal_extinction,
                                    sampling = sampling,
                                    n_method = n_method)),
                                    verbose = pars2[4])
    }
    if (is.nan(loglik) || is.na(loglik)) {
      DAISIE_ml_problem("nan", verbose = pars2[4])
      loglik <- -Inf
    }
  }
  return(loglik)
}
