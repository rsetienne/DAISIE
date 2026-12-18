test_that("DAISIE_plot_island and DAISIE_plot_age_diversity", {
  local_null_device()
  utils::data(Galapagos_datatable, package = "DAISIE")
  utils::data(Galapagos_datalist, package = "DAISIE")
  # two colonization times in the data table are older than the island
  expect_message(DAISIE_plot_island(Galapagos_datatable, island_age = 4),
                 "older than island age")
  expect_silent(DAISIE_plot_island(Galapagos_datalist))
  expect_silent(DAISIE_plot_age_diversity(Galapagos_datalist))
  expect_message(DAISIE_plot_age_diversity(Galapagos_datatable,
                                           island_age = 4,
                                           title = "Galapagos"),
                 "older than island age")
})

test_that("DAISIE_plot_input", {
  for (package in c("ggplot2", "ggtree", "phytools", "purrr", "tibble",
                    "tidytree", "dplyr", "tidyr")) {
    skip_if_not_installed(package)
  }
  local_null_device()
  set.seed(42)
  t1 <- ape::rtree(10)
  t1$tip.label <- gsub("t", "t1.", t1$tip.label)
  t2 <- ape::rtree(3)
  t2$tip.label <- gsub("t", "t2.", t2$tip.label)
  t3 <- ape::rtree(2)
  trees <- list(A = t1, B = t2, C = t3)
  tcols <- c(4.5, 5, 4.6)
  metadata <- tibble::tibble(clade = names(trees), endemic = TRUE,
                             uncertain = FALSE)
  metadata$endemic[3] <- FALSE
  metadata$uncertain[2] <- TRUE
  p <- DAISIE_plot_input(trees, age = 6, tcols = tcols, metadata = metadata,
                         mapping = ggplot2::aes(color = endemic,
                                                linetype = uncertain))
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  # without colonization times and metadata
  p2 <- DAISIE_plot_input(trees)
  expect_s3_class(p2, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p2))
})
