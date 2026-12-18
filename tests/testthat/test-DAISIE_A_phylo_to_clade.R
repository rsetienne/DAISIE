test_that("DAISIE_A_phylo_to_clade keeps the topology of the tree", {
  skip_if_not_installed("ape")
  phy <- ape::read.tree(text = "((a:1,b:1):1.5,c:2.5);")
  ranges <- c(a = "110", b = "001", c = "100")
  clade <- DAISIE_A_phylo_to_clade(phy, tip_ranges = ranges,
                                   tip_types = c(a = "E", b = "E", c = "I"),
                                   colonisation_time = 3)
  expect_equal(clade$colonisation_time, 3)
  nodes <- clade$nodes
  expect_equal(names(nodes), c("node", "parent", "age", "range", "type",
                               "species"))
  expect_equal(nodes$node, 1:5)
  # every node except the root has a parent that comes before it
  expect_equal(nodes$parent[1], 0)
  expect_true(all(nodes$parent[-1] < nodes$node[-1]))
  parent_label <- function(tip) {
    nodes$parent[nodes$species %in% tip]
  }
  # a and b are sisters (parent: the internal node of age 1), c is a
  # daughter of the root (age 2.5)
  expect_equal(parent_label("a"), parent_label("b"))
  expect_equal(nodes$age[parent_label("a")], 1)
  expect_equal(parent_label("c"), 1)
  expect_equal(nodes$age[1], 2.5)
  expect_equal(nodes$range[match(names(ranges), nodes$species)],
               unname(ranges))
  expect_equal(nodes$type[match(c("a", "b", "c"), nodes$species)],
               c("E", "E", "I"))
  # the same tree written the other way round
  phy2 <- ape::read.tree(text = "(c:2.5,(b:1,a:1):1.5);")
  clade2 <- DAISIE_A_phylo_to_clade(phy2, tip_ranges = ranges,
                                    colonisation_time = 3)
  nodes2 <- clade2$nodes
  expect_true(all(nodes2$parent[-1] < nodes2$node[-1]))
  expect_equal(nodes2$parent[nodes2$species %in% "a"],
               nodes2$parent[nodes2$species %in% "b"])
  expect_equal(nodes2$parent[nodes2$species %in% "c"], 1)
  expect_equal(nodes2$type[!is.na(nodes2$species)], rep("E", 3))
  # the ages of the parents are larger than those of their children
  for (n in list(nodes, nodes2)) {
    expect_true(all(n$age[n$parent[-1]] > n$age[-1]))
  }
  expect_error(DAISIE_A_phylo_to_clade(phy, tip_ranges = ranges,
                                       colonisation_time = 2),
               "older than the crown age")
})

test_that("a clade from a tree gives the same likelihood as the simulated clade", {
  skip_if_not_installed("ape")
  pars <- DAISIE_A_create_pars(n_islands = 2, lac = 1.5, mu = 0.2,
                               gam = 0.1, alpha = 0.5, k = 1,
                               clado_single = "split")
  set.seed(3)
  sims <- DAISIE_A_sim(time = 2.5, M = 10, pars = pars, replicates = 1,
                       verbose = FALSE)
  datalist <- DAISIE_A_sim_to_datalist(sims[[1]])
  # the largest clade of the simulation, written as a tree and converted back
  # (in a simulated clade, the tips are the nodes with a type)
  sizes <- vapply(datalist[-1], function(x) {
    sum(!is.na(x$clades[[1]]$nodes$type))
  }, numeric(1))
  k <- which.max(sizes) + 1
  expect_gte(sizes[k - 1], 3)
  clade <- datalist[[k]]$clades[[1]]
  nodes <- clade$nodes
  tips <- which(!is.na(nodes$type))
  nodes$species[tips] <- paste0("t", nodes$node[tips])
  n_tip <- length(tips)
  internal <- which(is.na(nodes$species))
  number <- integer(nrow(nodes))
  number[tips] <- seq_len(n_tip)
  number[internal] <- n_tip + seq_along(internal)
  edge <- cbind(number[nodes$parent[-1]], number[nodes$node[-1]])
  edge_length <- nodes$age[nodes$parent[-1]] - nodes$age[-1]
  phy <- structure(list(edge = edge, edge.length = edge_length,
                        tip.label = nodes$species[tips],
                        Nnode = length(internal)), class = "phylo")
  phy <- ape::reorder.phylo(phy, "cladewise")
  new_clade <- DAISIE_A_phylo_to_clade(
    phy,
    tip_ranges = stats::setNames(nodes$range[tips], nodes$species[tips]),
    tip_types = stats::setNames(nodes$type[tips], nodes$species[tips]),
    colonisation_time = clade$colonisation_time)
  new_datalist <- datalist
  new_datalist[[k]]$clades[[1]] <- new_clade
  expect_equal(as.numeric(DAISIE_A_loglik(pars, new_datalist)),
               as.numeric(DAISIE_A_loglik(pars, datalist)),
               tolerance = 1e-10)
})

test_that("the likelihood of a datalist made from a tree and a singleton", {
  skip_if_not_installed("ape")
  # the example of the DAISIE_A vignette
  phy <- ape::read.tree(text = "((sp1:1.2,sp2:1.2):0.8,sp3:2);")
  clade_a <- DAISIE_A_phylo_to_clade(
    phy, tip_ranges = c(sp1 = "100", sp2 = "110", sp3 = "011"),
    colonisation_time = 2.5)
  clade_b <- DAISIE_A_singleton_clade("010", type = "I",
                                      colonisation_time = NA)
  expect_false(is.na(clade_b$nodes$species))
  datalist <- list(
    list(island_age = 4, not_present = 1998, n_islands = 3),
    list(clades = list(clade_a), nonendemic_range = NA, missing = "100"),
    list(clades = list(clade_b), nonendemic_range = NA,
         missing = character(0))
  )
  pars <- DAISIE_A_create_pars(n_islands = 3, lac = 1, mu = 0.3, gam = 0.01,
                               alpha = 0.5, k = 2, disp = 0.2,
                               connectivity = "line")
  expect_true(is.finite(as.numeric(DAISIE_A_loglik(pars, datalist))))
})
