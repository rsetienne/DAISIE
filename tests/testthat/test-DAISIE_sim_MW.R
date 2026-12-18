test_that("DAISIE_sim_MW works", {

  skip(message = "Too slow to run")
  archipelago_data <- NULL
  rm(archipelago_data)
  utils::data(archipelago_data)
  replicates <- 2
  M <- 1000

  #M1 model
  pars <- c(0.025,	0.249,	1.873,	0.145,	1.15098E-13,	8.408,	51.37,	0.254,	0.047,	0.416)
  distance_dep <- 'power'
  cladogenesis_dep <- 'NULL'
  sigmoidal_par <- 'NULL'
  M1 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M1),'Empty result')

  # M14 model
  pars <- c(0.025849706,	0.25587591,	2.024864154,	0.143435441,	Inf,	0,	66.03008037,	0.285332264,	0.049967897,	0.406500832)
  distance_dep <- 'power'
  cladogenesis_dep <- 'NULL'
  sigmoidal_par <- 'NULL'
  M14 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M14),'Empty result')

  # M15 model
  pars <- c(0.008,	0.188,	1.942,	0.150,	Inf, 0, 67.65,	0.295,	0.060,	0.380, 0.231)
  distance_dep <- 'power'
  cladogenesis_dep <- 'additive'
  sigmoidal_par <- 'NULL'
  M15 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M15),'Empty result')

  # M16 model
  pars <- c( 0.040,	0.00002,	1.943,	0.150, Inf, 0,	67.50,	0.294,	0.059,	0.384,	0.026)
  distance_dep <- 'power'
  cladogenesis_dep <- 'interactive'
  sigmoidal_par <- 'NULL'
  M16 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M16),'Empty result')

  # M19 model
  pars <- c(0.040073803,	0,	1.945656546,	0.150429656,	Inf,	0,	67.25643672,	0.293635061,
            0.059096872,	0.382688527,	0.026510781)
  distance_dep <- 'power'
  cladogenesis_dep <- 'interactive'
  sigmoidal_par <- 'NULL'
  M19 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M19),'Empty result')

  # M17 model
  pars <- c(0.049,	0.116, 2.006,	0.156, Inf, 0,	67.29,	0.294,	0.057,	0.389, 42764.54)
  distance_dep <- 'power'
  cladogenesis_dep <- 'interactive1'
  sigmoidal_par <- 'NULL'
  M17 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M17),'Empty result')

  # M18 model
  pars <- c(0.044,	0.131,		1.964,	0.152, Inf, 0,	63.77,	0.286,	0.056,	0.391, 42566.78)
  distance_dep <- 'power'
  cladogenesis_dep <- 'interactive2'
  sigmoidal_par <- 'NULL'
  M18 <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M18),'Empty result')

  # sigmoidal colonization
  pars <- c(0.02,	0.25,	1.86,	0.14,	0.00000000001,	8.74,			108.35,	0.28,	0.05,	0.42,	0.17)
  distance_dep <- 'sigmoidal'
  sigmoidal_par <- 'colonisation'
  cladogenesis_dep <- 'NULL'
  M_sigm_col <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M_sigm_col),'Empty result')

  # sigmoidal anagenesis
  pars <- c(0.02,	0.26,	1.85,	0.14,	3.82029371116082E-13,	8.07,	51.51,	0.25,	1.07,	1.70,	293.64)
  distance_dep <- 'sigmoidal'
  sigmoidal_par <- 'anagenesis'
  cladogenesis_dep <- 'NULL'
  M_sigm_ana <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M_sigm_ana),'Empty result')

  # sigmoidal cladogenesis
  pars <- c(8.68,	0.31,	2.33,	0.17,	0.006,	1.57,	71.48,	0.30,	0.06,	0.37,2.26E+08)
  distance_dep <- 'sigmoidal'
  sigmoidal_par <- 'cladogenesis'
  cladogenesis_dep <- 'NULL'
  M_sigm_clado <- DAISIE_sim_MW(
    archipelago_data = archipelago_data,
    M = M,
    pars = pars,
    replicates = replicates,
    distance_dep = distance_dep,
    cladogenesis_dep = cladogenesis_dep,
    sigmoidal_par = sigmoidal_par,
    divdepmodel = 'CS'
  )
  testthat::expect(!is.null(M_sigm_clado),'Empty result')
})

test_that("DAISIE_sim_MW: a short simulation of two archipelagos", {
  utils::data(archipelago_data, package = "DAISIE")
  data2 <- archipelago_data[1:2, ]
  pars <- c(0.025, 0.249, 1.873, 0.145, 1.15098E-13, 8.408, 51.37, 0.254,
            0.047, 0.416)
  set.seed(1)
  suppressMessages(
    sims <- DAISIE_sim_MW(archipelago_data = data2, M = 20, pars = pars,
                          replicates = 2, distance_dep = "power")
  )
  expect_length(sims, 2)
  for (i in 1:2) {
    expect_length(sims[[i]], 2)
    top <- sims[[i]][[1]][[1]]
    expect_equal(top$island_age, data2$Age[i])
    expect_equal(top$area, data2$Area[i])
    expect_equal(top$distance, data2$Distance[i])
    expect_equal(top$name, as.character(data2$Archipelago[i]))
    expect_equal(top$not_present + length(sims[[i]][[1]]) - 1, 20)
  }
})

test_that("DAISIE_sim_MW: the local rates of the models", {
  utils::data(archipelago_data, package = "DAISIE")
  data2 <- archipelago_data[1:2, ]
  A <- data2$Area
  D <- data2$Distance
  M <- 100
  pars <- c(0.03, 0.2, 1.5, 0.1, 50, 0.3, 60, 0.25, 0.05, 0.4, 0.02)
  # the rates that DAISIE_sim_MW gives to the simulation of each archipelago
  local_rates <- function(...) {
    rates <- NULL
    testthat::local_mocked_bindings(
      DAISIE_sim = function(time, M, pars, replicates, ...) {
        rates <<- rbind(rates, pars)
        list(list(list(island_age = time, not_present = M)))
      },
      .package = "DAISIE"
    )
    suppressMessages(DAISIE_sim_MW(archipelago_data = data2, M = M,
                                   pars = pars, replicates = 1, ...))
    unname(rates)
  }
  expect_rates <- function(rates, expected) {
    expect_equal(rates, unname(expected))
  }
  lamc_0 <- pars[1]; y <- pars[2]; mu_0 <- pars[3]; x <- pars[4]
  K_0 <- pars[5]; z <- pars[6]; gam_0 <- pars[7]; alpha <- pars[8]
  lama_0 <- pars[9]; beta <- pars[10]; d0 <- pars[11]
  mu <- mu_0 * A^-x
  K <- K_0 * A^z
  gam <- gam_0 * D^-alpha / M
  laa <- lama_0 * D^beta
  expect_rates(local_rates(distance_dep = "power"),
               cbind(lamc_0 * A^y, mu, K, gam, laa))
  expect_rates(local_rates(distance_dep = "power",
                           cladogenesis_dep = "additive"),
               cbind(lamc_0 * A^y * D^d0, mu, K, gam, laa))
  expect_rates(local_rates(distance_dep = "power",
                           cladogenesis_dep = "interactive"),
               cbind(lamc_0 * A^(y + d0 * log(D)), mu, K, gam, laa))
  expect_rates(local_rates(distance_dep = "power",
                           cladogenesis_dep = "interactive1"),
               cbind(lamc_0 * A^(y + D / d0), mu, K, gam, laa))
  expect_rates(local_rates(distance_dep = "power",
                           cladogenesis_dep = "interactive2"),
               cbind(lamc_0 * A^(y + 1 / (1 + d0 / D)), mu, K, gam, laa))
  sigmoid <- function(d, x, d0, k) k * (d / d0)^x / (1 + (d / d0)^x)
  expect_rates(local_rates(distance_dep = "sigmoidal",
                           sigmoidal_par = "colonisation"),
               cbind(lamc_0 * A^y, mu, K,
                     (pars[7] - sigmoid(D, pars[8], d0, pars[7])) / M, laa))
  expect_rates(local_rates(distance_dep = "sigmoidal",
                           sigmoidal_par = "anagenesis"),
               cbind(lamc_0 * A^y, mu, K, gam,
                     sigmoid(D, pars[10], d0, pars[9])))
  expect_rates(local_rates(distance_dep = "sigmoidal",
                           sigmoidal_par = "cladogenesis"),
               cbind(sigmoid(D, pars[2], d0, pars[1]), mu, K, gam, laa))
  pars <- pars[1:10]
  expect_error(local_rates(distance_dep = "sigmoidal",
                           sigmoidal_par = "colonisation"),
               "Insufficient number of parameters")
})

test_that("DAISIE_sim_MW: island-wide diversity dependence and messages", {
  utils::data(archipelago_data, package = "DAISIE")
  data2 <- archipelago_data[1:2, ]
  pars <- c(0.025, 0.249, 1.873, 0.145, 50, 0.3, 51.37, 0.254, 0.047, 0.416)
  # the model is passed on to DAISIE_sim()
  models <- character(0)
  testthat::local_mocked_bindings(
    DAISIE_sim = function(time, M, pars, replicates, divdepmodel, ...) {
      models <<- c(models, divdepmodel)
      list(list(list(island_age = time, not_present = M)))
    },
    .package = "DAISIE"
  )
  msgs <- testthat::capture_messages(
    DAISIE_sim_MW(archipelago_data = data2, M = 20, pars = pars,
                  replicates = 1, divdepmodel = "IW"))
  expect_equal(models, c("IW", "IW"))
  # the local parameters are printed as a table, one line per archipelago
  table_lines <- unlist(strsplit(msgs[2], "\n"))
  expect_length(table_lines, 3)
  expect_match(table_lines[1], "lambda_c")
  expect_match(table_lines[2], as.character(data2$Archipelago[1]))
  expect_match(table_lines[3], as.character(data2$Archipelago[2]))
  expect_error(DAISIE_sim_MW(archipelago_data = data2, M = 20, pars = pars,
                             replicates = 1, divdepmodel = "GW"),
               "divdepmodel must be 'CS' or 'IW'")
})

test_that("DAISIE_sim_MW: a short simulation with island-wide diversity dependence", {
  utils::data(archipelago_data, package = "DAISIE")
  data2 <- archipelago_data[1:2, ]
  pars <- c(0.025, 0.249, 1.873, 0.145, 50, 0.3, 51.37, 0.254, 0.047, 0.416)
  set.seed(2)
  suppressMessages(
    sims <- DAISIE_sim_MW(archipelago_data = data2, M = 20, pars = pars,
                          replicates = 1, divdepmodel = "IW")
  )
  for (i in 1:2) {
    top <- sims[[i]][[1]][[1]]
    # the island-wide format has the table of branching times
    expect_false(is.null(top$brts_table))
    expect_equal(top$area, data2$Area[i])
    expect_equal(top$name, as.character(data2$Archipelago[i]))
  }
})
