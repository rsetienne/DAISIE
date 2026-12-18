#' DAISIE tree plot
#'
#' Shows the phylogenies of the multiple clades present on the island
#'
#' @param trees A list of trees, in phylo format, named after their respective clades
#' @param age The age of the island, on the same scale as the branch lengths of the trees. If unspecified, the depth of the deepest stem across trees.
#' @param tcols A vector of colonization times, with one value per clade. Order must be the same as in `trees`. If unspecified, all clades are assigned the age of the island as colonization time.
#' @param metadata Optional data frame with clade-level metadata. One column must be named "clade".
#' @param mapping Optional aesthetic mapping to apply to the trees, as returned by the `ggplot2::aes` function. Mapped variables can be anything in the columns of the `data` node-wise data frame associated to the `ggtree` plot being created (e.g. node, label, clade, mrca) or anything in the columns of the clade-wise `metadata`, if provided (in this case the aesthetics is mapped to all nodes within each clade).
#' @param xlen Length of the extra tips grafted to each tree at the island age. These are a hack for scaling the plot. Keep this value small.
#' @param pargs Optional arguments to be passed to `geom_point` when plotting points at colonization events (e.g. size, shape...).
#' @param bckgd Optional background color of the figure. This is because we use rectangles as a hack to hide tree branches prior to island colonization. Default to white background.
#'
#' @return A `ggtree` plot, which is also a `ggplot` object. The output is fully customizable, as any `ggplot` object.
#'
#' @examples
#'
#'  # check whether package tibble has been installed
#'  if (!requireNamespace('tibble', quietly = TRUE)) {
#'     cat("Package tibble needed for this function to work. Please install it.")
#'  } else {
#'  set.seed(42)
#'
#'  # Random trees
#'  t1 <- ape::rtree(10)
#'  t1$tip.label <- gsub("t", "t1.", t1$tip.label)
#'  t2 <- ape::rtree(3)
#'  t2$tip.label <- gsub("t", "t2.", t2$tip.label)
#'  t3 <- ape::rtree(2)
#'  trees <- list(t1, t2, t3)
#'  names(trees) <- c("A", "B", "C")
#'
#'  # Toy colonization events for each clade
#'  tcols <- c(4.5, 5, 4.6)
#'
#'  # Toy metadata
#'  metadata <- tibble::tibble(
#'    clade = names(trees),
#'    endemic = TRUE,  # whether each clade is endemic
#'    uncertain = FALSE  # whether colonization time is known for sure
#'  )
#'  metadata$endemic[3] <- FALSE
#'  metadata$uncertain[2] <- TRUE
#'
#'  # Island age
#'  age <- 5
#'
#'  # Make a plot
#'  p <- DAISIE_plot_input(
#'    trees,
#'    age,
#'    tcols,
#'    metadata,
#'    mapping = ggplot2::aes(color = endemic, linetype = uncertain),
#'    pargs = list(size = 3)
#'  )
#' p
#' }
#'
#' @author Raphael Scherrer (github.com/rscherrer)
#' @importFrom magrittr %>%
#' @export
DAISIE_plot_input <- function(
  trees, age = NULL, tcols = NULL, metadata = NULL, mapping = NULL,
  xlen = 0.001, pargs = NULL, bckgd = "white"
) {
  # check whether necessary packages have been installed.
  needs_installation_of_dependencies <- FALSE
  dependencies <- c(
    "dplyr",
    "ggplot2",
    "ggtree",
    "tidytree",
    "tidyr",
    "purrr",
    "ape",
    "phytools",
    "tibble"
  )
  for (dependency in dependencies) {
    if (!requireNamespace(dependency, quietly = TRUE)) {
      cat(paste0(
        "Package ",
        dependency ,
        " is needed for this function to work. Please install it."))
      needs_installation_of_dependencies <- TRUE
    }
  }

  if (!needs_installation_of_dependencies) {

    # lint fix
    clade <- NULL
    data <- NULL
    node <- NULL
    mrca <- NULL
    y <- NULL
    tcol <- NULL

    # Function to stick a layer of white rectangles to hide some parts
    white_rect <- function(xmin, xmax, ymin, ymax, color = "white") {
      ggplot2::geom_rect(
        xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, color = color,
        fill = color
      )
    }

    if (is.null(age)) age <- max(purrr::map_dbl(
      trees, ~ max(ape::node.depth.edgelength(.x))
    ))
    if (is.null(tcols)) tcols <- rep(age, length(trees))
    if (length(tcols) != length(trees)) {
      stop("tcols must have one value per clade.")
    }

    # Before we add fake tips, identify the actual tips and assign clades
    tipclades <- list(
      label = purrr::map(trees, ~ .x$tip.label),
      clade = purrr::map2(names(trees), trees, ~ rep(.x, length(.y$tip.label)))
    ) %>% purrr::map_dfc(~ do.call("c", .x))

    # Give the extra tips labels that do not occur in the input trees.
    extra_labels <- utils::tail(
      make.unique(c(tipclades$label, rep("new", length(trees)))),
      length(trees)
    )
    trees <- purrr::map2(trees, extra_labels, function(tree, extra_label) {
      crown <- max(ape::node.depth.edgelength(tree))
      stem <- age - crown

      # A positive graft position creates a node distinct from the crown.
      # When the crown is at island emergence, restore the zero stem after
      # grafting so it stays distinct without shifting the original tree.
      graft_position <- if (stem == 0) 1 else stem
      tree$root.edge <- graft_position
      tree <- phytools::bind.tip(
        tree, extra_label, edge.length = xlen, where = "root",
        position = graft_position
      )
      if (stem == 0) {
        extra_tip <- match(extra_label, tree$tip.label)
        graft_node <- tree$edge[tree$edge[, 2] == extra_tip, 1]
        stem_edge <- tree$edge[, 1] == graft_node & tree$edge[, 2] != extra_tip
        tree$edge.length[stem_edge] <- 0
      }
      tree
    })

    # Concatenate all the trees together
    tree <- purrr::reduce(trees, ape::bind.tree)

    # Total number of tips
    ntips <- ape::Ntip(tree)

    # Plot the meta-tree
    p <- ggtree::ggtree(tree, ladderize = FALSE)
    p <- ggtree::revts(p)
    p <- p + ggtree::theme_tree2()

    # Hide the extra tips near the island age (those are here to make sure that
    # the stems of the different subtrees go all the way to the island age)
    p <- p + ggplot2::ylim(c(1, ntips))
    p <- p + white_rect(-age, -age + xlen, 1, ntips, color = bckgd)

    # For each clade, hide the stem up to the colonization event
    ymax <- 0
    ymin <- 0

    for (i in seq_along(trees)) {
      ymin <- ymax + 1
      ymax <- ymin + ape::Ntip(trees[[i]]) - 1
      p <- p + white_rect(-age, -tcols[i], ymin, ymax, color = bckgd)
    }

    # Add a dashed line for island emergence
    p <- p + ggplot2::geom_vline(xintercept = -age, lty = 2)

    # Assign clades to tips
    p$data <- dplyr::left_join(p$data, tipclades, by = "label")

    # Infer the clades of the internal nodes based on tips
    nodeclades <- p$data %>%
      dplyr::group_by(clade) %>%
      tidyr::nest() %>%
      dplyr::filter(!is.na(clade)) %>%
      dplyr::mutate(mrca = purrr::map_if(
        data,
        ~ nrow(.x) > 1,
        ~ ape::getMRCA(tree, .x$label),
        .else = ~ .x$node[1]
      ) %>% unlist) %>%
      dplyr::mutate(node = purrr::map2(
        data,
        mrca,
        function(x, y) {
          out <- y
          if (nrow(x) > 1) out <- c(out, tidytree::offspring(tree, y))
          out
        }
      )) %>%
      dplyr::select(-data) %>%
      tidyr::unnest(cols = c(node)) %>%
      dplyr::ungroup()

    node_index <- match(p$data$node, nodeclades$node)
    p$data$clade <- nodeclades$clade[node_index]
    p$data$mrca <- nodeclades$mrca[node_index]

    # Look up the crown coordinates and colonization times by their keys.
    colonization <- dplyr::distinct(nodeclades, clade, mrca)
    colonization$y <- p$data$y[match(colonization$mrca, p$data$node)]
    colonization$tcol <- tcols[match(colonization$clade, names(trees))]

    if (!is.null(metadata)) {
      p$data <- dplyr::left_join(p$data, metadata, by = "clade")
      colonization <- dplyr::left_join(colonization, metadata, by = "clade")
    }

    if (!is.null(mapping)) p <- p + mapping

    pargs <- c(
      list(data = colonization, mapping = ggplot2::aes(x = -tcol, y = y)),
      pargs
    )
    geom_point_ <- ggplot2::geom_point
    p <- p + do.call("geom_point_", pargs)

    return(p)
  }
}
