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
  # Use a nonalphabetical order to catch positional matches of tcols.
  unsorted_trees <- trees[c("C", "A", "B")]
  tcols <- c(4.6, 4.5, 5)
  metadata <- tibble::tibble(clade = names(unsorted_trees), endemic = TRUE,
                             uncertain = FALSE)
  metadata$endemic[3] <- FALSE
  metadata$uncertain[2] <- TRUE
  p <- DAISIE_plot_input(unsorted_trees, age = 6, tcols = tcols,
                         metadata = metadata, mapping = ggplot2::aes(
                           color = endemic, linetype = uncertain
                         ))
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  points <- p$layers[[length(p$layers)]]$data
  expect_equal(nrow(points), length(trees))
  expect_equal(points$tcol[match(names(unsorted_trees), points$clade)], tcols)

  # By default the deepest crown lies exactly at the island's age.
  expect_warning(p2 <- DAISIE_plot_input(trees), NA)
  expect_s3_class(p2, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p2))
  points <- p2$layers[[length(p2$layers)]]$data
  expect_equal(nrow(points), length(trees))
  expect_setequal(points$clade, names(trees))
  expect_true(all(is.finite(points$y)))

  # Two crowns at that age still have distinct nodes.
  tied <- trees
  tied$D <- tied$A
  tied$D$tip.label <- sub("^t1\\.", "t4.", tied$D$tip.label)
  expect_warning(p3 <- DAISIE_plot_input(tied), NA)
  expect_no_error(ggplot2::ggplot_build(p3))
  points <- p3$layers[[length(p3$layers)]]$data
  expect_equal(nrow(points), length(tied))
  expect_setequal(points$clade, names(tied))
  expect_equal(length(unique(points$mrca)), length(tied))
  expect_true(all(is.finite(points$y)))
  tied_crowns <- points$mrca[match(c("A", "D"), points$clade)]
  crown_age <- max(ape::node.depth.edgelength(tied$A))
  expect_equal(p3$data$x[match(tied_crowns, p3$data$node)], rep(-crown_age, 2))
})
