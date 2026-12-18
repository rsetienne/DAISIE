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
