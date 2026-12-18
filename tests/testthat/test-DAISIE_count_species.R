test_that("DAISIE_count_species counts colonizations, species and clade sizes", {
  utils::data(islands_1type_1000reps, package = "DAISIE")
  islands <- islands_1type_1000reps[1:5]
  counts <- DAISIE_count_species(islands)
  expect_equal(names(counts),
               c("clade_sizes_sorted", "size_largest_clade",
                 "mean_clade_size", "number_colonisations",
                 "total_number_species"))
  sizes <- lapply(islands, function(island) {
    vapply(island[-1], function(clade) {
      length(clade$branching_times) - 1 + clade$missing_species
    }, numeric(1))
  })
  expect_equal(counts$clade_sizes_sorted, lapply(sizes, sort))
  expect_equal(counts$size_largest_clade, vapply(sizes, max, numeric(1)))
  expect_equal(counts$mean_clade_size,
               round(vapply(sizes, mean, numeric(1)), 2))
  expect_equal(counts$number_colonisations, lengths(sizes))
  expect_equal(counts$total_number_species, vapply(sizes, sum, numeric(1)))
  # the species at the present of the simulations
  final <- vapply(islands, function(island) {
    stt <- island[[1]]$stt_all
    sum(stt[nrow(stt), c("nI", "nA", "nC")])
  }, numeric(1))
  expect_equal(counts$total_number_species, final)
  unsorted <- DAISIE_count_species(islands, sort_clade_sizes = FALSE)
  expect_equal(names(unsorted)[1], "clade_sizes")
  expect_equal(unsorted$clade_sizes, sizes)
  # one island (not in a list of islands)
  one <- DAISIE_count_species(islands[[2]])
  expect_equal(one$total_number_species, counts$total_number_species[2])
})

test_that("DAISIE_count_species with islands without species and one replicate", {
  utils::data(islands_1type_1000reps, package = "DAISIE")
  islands <- islands_1type_1000reps[1:2]
  empty <- list(list(island_age = 4, not_present = 1000))
  counts <- DAISIE_count_species(islands)
  # an island without species, first or last
  first <- DAISIE_count_species(c(list(empty), islands))
  last <- DAISIE_count_species(c(islands, list(empty)))
  for (k in seq_along(counts)) {
    expect_length(first[[k]], 3)
    expect_equal(first[[k]][2:3], counts[[k]])
    expect_equal(last[[k]][1:2], counts[[k]])
  }
  expect_equal(first$total_number_species[1], 0)
  expect_equal(first$number_colonisations[1], 0)
  expect_equal(first$size_largest_clade[1], 0)
  expect_equal(first$clade_sizes_sorted[[1]], 0)
  expect_equal(last$mean_clade_size[3], 0)
  # a list with one island is a list of islands, not one island
  one <- DAISIE_count_species(islands[1])
  for (k in seq_along(counts)) {
    expect_equal(one[[k]], counts[[k]][1])
  }
})
