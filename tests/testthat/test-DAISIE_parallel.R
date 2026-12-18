duplicate_clades <- function(datalist, ids) {
  # appends copies (with a different name) of the clades in datalist[ids]
  for (i in ids) {
    clade <- datalist[[i]]
    clade$colonist_name <- paste(clade$colonist_name, "copy")
    datalist[[length(datalist) + 1]] <- clade
  }
  datalist
}

test_that("identical clades are computed once and counted for each copy", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  datalist <- duplicate_clades(Galapagos_datalist, c(2, 2, 4))
  pars1 <- c(2.55, 2.68, Inf, 0.0093, 1.01)
  pars2 <- c(40, 0, 1, 0)
  plan <- DAISIE:::DAISIE_loglik_CS_plan(pars1 = pars1,
                                         pars2 = pars2,
                                         datalist = datalist)
  # one unit for logp0 and one for each distinct clade (the Galapagos data
  # already contain two identical clades)
  n_clades <- length(datalist) - 1
  n_distinct <- length(unique(lapply(
    datalist[-1],
    function(clade) clade[c("stac", "branching_times", "missing_species")])))
  expect_equal(n_distinct, n_clades - 4)
  expect_equal(length(plan$units), 1 + n_distinct)

  # the loglikelihood is the sum over all clades, copies included
  logp0 <- DAISIE:::DAISIE_loglik_CS_choice(
    pars1 = pars1, pars2 = pars2, brts = datalist[[1]]$island_age,
    stac = 0, missnumspec = 0)
  numimm <- datalist[[1]]$not_present + n_clades
  expected <- datalist[[1]]$not_present * logp0 -
    DAISIE:::logcondprob(numcolmin = 1, numimm = numimm, logp0 = logp0)
  for (i in 2:length(datalist)) {
    expected <- expected + DAISIE:::DAISIE_loglik_CS_choice(
      pars1 = pars1, pars2 = pars2, datalist = datalist[[i]],
      brts = datalist[[i]]$branching_times, stac = datalist[[i]]$stac,
      missnumspec = datalist[[i]]$missing_species)
  }
  expect_equal(DAISIE_loglik_CS(pars1 = pars1, pars2 = pars2,
                                datalist = datalist),
               expected, tolerance = 1e-12)

  # the same for DAISIE_DE
  pars1_DE <- c(2.55, 2.68, 2.68, 0.0093, 1.01)
  plan_DE <- DAISIE:::DAISIE_DE_loglik_CS_plan(pars1 = pars1_DE,
                                               pars2 = pars2,
                                               datalist = datalist)
  expect_equal(length(plan_DE$units), 1 + n_distinct)
  expected_DE <- 0
  logp0_DE <- DAISIE:::DAISIE_DE_logp0(island_age = datalist[[1]]$island_age,
                                       pars1 = pars1_DE,
                                       reltolint = 1e-15, abstolint = 1e-15)
  expected_DE <- datalist[[1]]$not_present * logp0_DE -
    log(1 - exp(numimm * logp0_DE))
  for (i in 2:length(datalist)) {
    expected_DE <- expected_DE + DAISIE:::DAISIE_DE_loglik(
      pars1 = pars1_DE, brts = datalist[[i]]$branching_times,
      missnumspec = datalist[[i]]$missing_species, stac = datalist[[i]]$stac,
      methode = "odeint::runge_kutta_cash_karp54", reltolint = 1e-15,
      abstolint = 1e-15, sampling = "n")
  }
  expect_equal(DAISIE_DE_loglik_CS(pars1 = pars1_DE, pars2 = pars2,
                                   datalist = datalist),
               expected_DE, tolerance = 1e-12)
})

test_that("a clade with likelihood zero gives -Inf, also for several islands", {
  utils::data(Galapagos_datalist, package = "DAISIE")
  # K = 3 is smaller than the clade of 15 species, which is the third clade
  # (the fourth unit, after logp0); the serial computation stops there
  pars1 <- c(0.3, 0.1, 3, 0.004, 0.9)
  pars2 <- c(30, 11, 0, 0)
  plan <- DAISIE:::DAISIE_loglik_CS_plan(pars1, pars2, Galapagos_datalist)
  unit_logliks <- suppressWarnings(DAISIE:::DAISIE_eval_units(plan$units))
  expect_equal(unit_logliks[4], -Inf)
  expect_true(all(is.na(unit_logliks[-(1:4)])))
  expect_equal(suppressWarnings(
    DAISIE_loglik_CS(pars1, pars2, Galapagos_datalist)), -Inf)
  # the units of the second island are not computed either
  expect_equal(suppressWarnings(DAISIE:::DAISIE_loglik_CS_islands(
    pars1_list = list(pars1, c(0.3, 0.1, Inf, 0.004, 0.9)),
    pars2 = pars2,
    datalist_list = list(Galapagos_datalist, Galapagos_datalist))), -Inf)
})

test_that("clades with a different colonization history are not identical", {
  clade <- list(stac = 2, branching_times = c(4, 3, 1), missing_species = 0,
                type1or2 = 1, all_colonisations = list(list(event_times = 1)))
  other <- clade
  other$all_colonisations <- list(list(event_times = 2))
  fields <- c("stac", "branching_times", "missing_species", "type1or2")
  expect_equal(DAISIE:::DAISIE_clade_key(clade, fields),
               DAISIE:::DAISIE_clade_key(other, fields))
  fields <- c(fields, "all_colonisations")
  expect_false(DAISIE:::DAISIE_clade_key(clade, fields) ==
                 DAISIE:::DAISIE_clade_key(other, fields))
  # integer and double branching times are the same
  other <- clade
  other$branching_times <- c(4L, 3L, 1L)
  expect_equal(DAISIE:::DAISIE_clade_key(clade, fields),
               DAISIE:::DAISIE_clade_key(other, fields))
})

test_that("the slowest units are started first and the load is balanced", {
  cost <- c(1, 10, 1, 1, 5, 1, 1, 1)
  chunks <- DAISIE:::DAISIE_make_chunks(cost, n_workers = 2)
  expect_equal(length(chunks), 6)
  expect_equal(sort(unlist(chunks)), seq_along(cost))
  # the most costly unit is alone in the first chunk, the next one in the
  # second
  expect_equal(chunks[[1]], 2)
  expect_equal(chunks[[2]], 5)
  loads <- vapply(chunks, function(idx) sum(cost[idx]), numeric(1))
  expect_true(all(diff(loads) <= 0))
})

test_that("parallel and serial computation give identical results", {
  skip_on_cran()
  skip_on_covr()
  utils::data(Galapagos_datalist, package = "DAISIE")
  datalist <- duplicate_clades(Galapagos_datalist, 2)
  pars1 <- c(0.3, 0.1, 20, 0.004, 0.9)
  pars2 <- c(40, 11, 1, 0)
  pars1_DE <- c(2.55, 2.68, 2.68, 0.0093, 1.01)
  serial <- DAISIE_loglik_CS(pars1, pars2, datalist)
  serial_DE <- DAISIE_DE_loglik_CS(pars1_DE, pars2, datalist)

  DAISIE_parallel_start(cpus = 2)
  on.exit(DAISIE_parallel_stop())
  expect_false(is.null(DAISIE:::.DAISIE_parallel$cl))
  expect_identical(DAISIE_loglik_CS(pars1, pars2, datalist), serial)
  expect_identical(DAISIE_DE_loglik_CS(pars1_DE, pars2, datalist), serial_DE)
  # the evaluation times of the units are recorded for the next evaluation
  expect_true(length(ls(DAISIE:::.DAISIE_parallel$cost)) > 0)
  DAISIE_parallel_stop()
  expect_equal(length(ls(DAISIE:::.DAISIE_parallel, all.names = TRUE)), 0)
})

test_that("DAISIE_ML starts the workers once and gives the serial result", {
  skip_on_cran()
  skip_on_covr()
  utils::data(Galapagos_datalist, package = "DAISIE")
  counter <- new.env()
  counter$n <- 0
  trace(DAISIE:::DAISIE_make_cluster,
        bquote(assign("n", .(counter)$n + 1, envir = .(counter))),
        print = FALSE,
        where = asNamespace("DAISIE"))
  on.exit(untrace(DAISIE:::DAISIE_make_cluster,
                  where = asNamespace("DAISIE")))
  fit <- function(parallel) {
    invisible(utils::capture.output(suppressMessages(out <- DAISIE_ML(
      datalist = Galapagos_datalist,
      initparsopt = c(2.5, 2.7, 0.009, 1.01),
      idparsopt = c(1, 2, 4, 5),
      parsfix = Inf,
      idparsfix = 3,
      ddmodel = 0,
      res = 30,
      tol = c(1e-3, 1e-4, 1e-6),
      parallel = parallel,
      cpus = 2))))
    out
  }
  serial <- fit("no")
  expect_equal(counter$n, 0)
  in_parallel <- fit("local")
  expect_equal(counter$n, 1)
  expect_identical(in_parallel, serial)
  # the workers are stopped afterwards
  expect_equal(length(ls(DAISIE:::.DAISIE_parallel, all.names = TRUE)), 0)
})

test_that("DAISIE_MW_ML gives the same result in parallel", {
  skip_on_cran()
  skip_on_covr()
  utils::data(archipelagos41, package = "DAISIE")
  datalist <- archipelagos41[1:6]
  initparsopt <- c(0.040073803, 1.945656546, 0.150429656, 67.25643672,
                   0.293635061, 0.059096872, 0.382688527, 0.026510781)
  loglik <- function(pars, parallel) {
    DAISIE:::DAISIE_MW_loglik_choosepar(
      trparsopt = pars / (1 + pars),
      trparsfix = c(0, 1, 0),
      idparsopt = c(1, 3, 4, 7, 8, 9, 10, 11),
      idparsfix = c(2, 5, 6),
      pars2 = c(10, 0, 0, 0, NA),
      datalist = datalist,
      methode = 'odeint::runge_kutta_cash_karp54',
      abstolint = 1e-16,
      reltolint = 1e-10,
      distance_dep = 'area_interactive_clado',
      parallel = parallel,
      cpus = 2)
  }
  serial <- c(loglik(initparsopt, 'no'), loglik(1.1 * initparsopt, 'no'))
  DAISIE_parallel_start(cpus = 2)
  in_parallel <- c(loglik(initparsopt, 'local'), loglik(1.1 * initparsopt, 'local'))
  DAISIE_parallel_stop()
  expect_identical(in_parallel, serial)

  counter <- new.env()
  counter$n <- 0
  trace(DAISIE:::DAISIE_make_cluster,
        bquote(assign("n", .(counter)$n + 1, envir = .(counter))),
        print = FALSE,
        where = asNamespace("DAISIE"))
  on.exit(untrace(DAISIE:::DAISIE_make_cluster,
                  where = asNamespace("DAISIE")))
  fit <- function(parallel) {
    invisible(utils::capture.output(suppressWarnings(suppressMessages(
      out <- DAISIE_MW_ML(
        datalist = datalist,
        initparsopt = initparsopt,
        idparsopt = c(1, 3, 4, 7, 8, 9, 10, 11),
        parsfix = c(0, Inf, 0),
        idparsfix = c(2, 5, 6),
        res = 10,
        ddmodel = 0,
        methode = 'odeint::runge_kutta_cash_karp54',
        cpus = 2,
        parallel = parallel,
        optimmethod = 'simplex',
        tol = c(1E-1, 1E-2, 1E-3),
        distance_type = 'continent',
        distance_dep = 'area_interactive_clado',
        maxiter = 30)))))
    out
  }
  serial_fit <- fit('no')
  expect_equal(counter$n, 0)
  parallel_fit <- fit('local')
  # the workers are started once for the whole optimization
  expect_equal(counter$n, 1)
  expect_identical(parallel_fit, serial_fit)
  expect_equal(length(ls(DAISIE:::.DAISIE_parallel, all.names = TRUE)), 0)
})

test_that("the workers load the same copy of DAISIE as the session", {
  skip_on_cran()
  skip_on_covr()
  cl <- DAISIE_parallel_start(cpus = 2)
  on.exit(DAISIE_parallel_stop())
  worker_paths <- unlist(parallel::clusterCall(cl, getNamespaceInfo,
                                               "DAISIE", "path"))
  expect_equal(normalizePath(worker_paths),
               rep(normalizePath(getNamespaceInfo("DAISIE", "path")),
                   length(cl)))
})
