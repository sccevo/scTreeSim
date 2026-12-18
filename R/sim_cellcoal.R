# CellCoal on a tree of scTreeSim: the tree is the genealogy of the cells (CellCoal -T) and CellCoal simulates
# the mutations and the single-cell experiment on it. CellCoal reads a branch length as the expected number
# of mutations per site of each of the two haplotypes of a cell, and ignores the root edge of the tree (it
# adds its own trunk, of -k times the mean depth of the tips, and the healthy outgroup).

# name of the tree file in the run folder
.cellcoal_tree_file <- "sctreesim_tree.nwk"

#' CellCoal on a tree
#'
#' Runs CellCoal (see [cellcoal_run()]) with `tree` as the genealogy of the cells: CellCoal simulates the
#' somatic mutations, the single-cell amplification and the sequencing on it, with the options in `args`
#' and `config`. CellCoal adds a healthy outgroup cell (`outgcell`), unless `--no-outgroup`.
#'
#' The branch lengths are the evolutionary distances of the clock model, in expected substitutions per
#' (diploid) site as in [sim_gt16_nt_diploid()]: a branch of distance \eqn{d} carries on average \eqn{d L}
#' mutations over \eqn{L} sites. CellCoal counts mutations per site of each haplotype, so the tree it reads
#' has branch lengths \eqn{d / 2}. The mutation rate of CellCoal (`-u`) has no effect on a given tree.
#'
#' CellCoal ignores the root edge of a tree and puts a trunk of its own between the healthy root and the
#' MRCA of the cells, of `-k` times the mean distance from the MRCA to the tips. With `root_edge = TRUE`,
#' `-k` is set so that the trunk is the root edge of `tree` (no trunk if the tree has no root edge); with
#' `root_edge = FALSE`, the trunk is that of CellCoal (`-k`, default 0.5). Every replicate (`-n`) uses the
#' same tree. Options of CellCoal for its own genealogies (population size, growth, demographic periods,
#' demes) do not apply. Single-child nodes (trees simulated with `collapse = FALSE`) are merged into their
#' branches, with their distances added.
#'
#' @param tree a treedata object, with the sampled cells only (no dead cells, `status` 0): e.g. from
#'   [sim_adb_ntaxa_samp()]. Its tip labels name the cells in CellCoal.
#' @param args,config,files,dir,timeout,echo,error options of CellCoal and of the run, see [cellcoal_run()].
#'   They must not give a tree (`-T`, `--tree file=`, `tree_file`), nor `-k` if `root_edge = TRUE`.
#' @param clock a clock model, e.g. [clock_strict()]; `NULL` = use the `distance` column of `tree` (see
#'   [clock_tree()])
#' @param root_edge if `TRUE` (default), the root edge of `tree` is the trunk of CellCoal
#'
#' @return a run of CellCoal (see [cellcoal_run()]; read its results with [cellcoal_read()]), with also
#'   * `tree`: `tree` with the `distance` of every branch (see [clock_tree()]),
#'   * `cells`: a data frame with columns `cell` (the name in CellCoal) and `node` (the tip in `tree`).
#' @seealso [clock_strict()], [clock_relaxed()], [spike()] for clock models, [clock_tree()] to store
#'   and reuse a clock draw, [cellcoal_tree_file()] to write the tree for a run with options of your own
#' @family CellCoal interface
#' @export
sim_cellcoal <- function(tree, args = character(), config = NULL, clock = clock_strict(), root_edge = TRUE,
                         files = NULL, dir = NULL, timeout = Inf, echo = FALSE, error = TRUE) {
  stopifnot(methods::is(tree, "treedata"))
  args <- .cellcoal_args(args)
  .cellcoal_check_tree_options(args, config, root_edge)

  tree_dir <- tempfile("cellcoal-tree-")
  dir.create(tree_dir)
  on.exit(unlink(tree_dir, recursive = TRUE), add = TRUE)
  tree_file <- cellcoal_tree_file(tree, file.path(tree_dir, .cellcoal_tree_file), clock = clock, root_edge = root_edge)

  run <- cellcoal_run(c(tree_file$args, args), config = config, files = c(files, tree_file$file), dir = dir,
                      timeout = timeout, echo = echo, error = error)
  run$tree <- tree_file$tree
  run$cells <- tree_file$cells
  run
}

#' Tree file for CellCoal
#'
#' Writes `tree` as a Newick file that CellCoal reads as the genealogy of the cells (`-T`), for a run of
#' [cellcoal_run()] with options of your own. [sim_cellcoal()] writes the same file and runs CellCoal on it.
#'
#' The branch lengths of the file are the distances of the clock model divided by 2: scTreeSim counts
#' expected substitutions per (diploid) site, CellCoal mutations per site of each haplotype (see
#' [sim_cellcoal()]). Single-child nodes are merged into their branches, with their distances added, and
#' the root edge is left out, as CellCoal ignores it. CellCoal puts a trunk of its own between the healthy
#' root and the MRCA of the cells, of `-k` times the mean distance from the MRCA to the tips: with
#' `root_edge = TRUE`, `args` has the `-k` that makes the trunk the root edge of `tree` (`-k0` if the tree
#' has no root edge). CellCoal takes the number of cells from the tree.
#'
#' @inheritParams sim_cellcoal
#' @param file the Newick file to write
#'
#' @return a list with
#'   * `file`: the path of the file,
#'   * `args`: the options of CellCoal for the tree, `-T` with the file name and, with `root_edge = TRUE`,
#'     `-k`; pass them to [cellcoal_run()] with `files = file`,
#'   * `tree`: `tree` with the `distance` of every branch (see [clock_tree()]),
#'   * `cells`: a data frame with columns `cell` (the name in CellCoal) and `node` (the tip in `tree`).
#' @examples
#' \dontrun{
#' tree <- sim_adb_ntaxa_samp(n_tips = 20)
#' tf <- cellcoal_tree_file(tree, file.path(tempdir(), "tree.nwk"), clock = clock_strict(0.001))
#' run <- cellcoal_run(c(tf$args, "-n1", "-l1000", "-1", "-6", "-#1"), files = tf$file)
#' }
#' @family CellCoal interface
#' @export
cellcoal_tree_file <- function(tree, file, clock = clock_strict(), root_edge = TRUE) {
  stopifnot(methods::is(tree, "treedata"))
  stopifnot(is.character(file), length(file) == 1, nzchar(file))
  stopifnot(is.null(clock) || inherits(clock, "clock_model"))
  stopifnot(is.logical(root_edge), length(root_edge) == 1, !is.na(root_edge))

  phy <- tree@phylo
  n_tips <- ape::Ntip(phy)
  if (n_tips < 2) stop("`tree` must have at least 2 cells.", call. = FALSE)
  if ("status" %in% names(tree@data) && any(tree@data$status[tree@data$node <= n_tips] == 0)) {
    stop("`tree` has dead cells (`status` 0). Simulate it with sampling, e.g. sim_adb_ntaxa_samp().", call. = FALSE)
  }
  .cellcoal_check_labels(phy$tip.label)
  if (nchar(basename(file)) > 119) stop("CellCoal reads file names of at most 119 characters.", call. = FALSE)

  # one clock draw for all replicates
  if (!is.null(clock)) tree <- clock_tree(tree, clock)
  d <- .node_distances(tree)

  # branch lengths per haplotype, without the root edge and the node labels; single-child nodes are merged into their
  # branches, and a single-child root into the trunk
  phy$edge.length <- d[phy$edge[, 2]] / 2
  phy$root.edge <- NULL
  phy$node.label <- NULL
  phy <- ape::collapse.singles(phy, root.edge = TRUE)
  trunk <- d[n_tips + 1L] / 2 + if (is.null(phy$root.edge)) 0 else phy$root.edge
  phy$root.edge <- NULL
  ape::write.tree(phy, file, digits = 15)

  args <- paste0("-T", basename(file))
  if (root_edge) {
    # the trunk of CellCoal is -k times the mean depth of the tips
    depth <- mean(ape::node.depth.edgelength(phy)[seq_len(n_tips)])
    if (trunk > 0 && depth == 0) {
      stop("The tips of `tree` are at distance 0 from its root, so CellCoal cannot make a trunk of the root edge; ",
           "use `root_edge = FALSE`.", call. = FALSE)
    }
    args <- c(args, paste0("-k", if (trunk == 0) 0 else format(trunk / depth, digits = 15)))
  }
  list(file = file, args = args, tree = tree,
       cells = data.frame(cell = phy$tip.label, node = match(phy$tip.label, tree@phylo$tip.label)))
}

# the tree and its trunk are set by sim_cellcoal(); a mutation rate has no effect on a given tree
.cellcoal_check_tree_options <- function(args, config, root_edge) {
  # the value of a group of options (--tree file=...,transform=...) is the argument after it
  group <- c("", utils::head(args, -1))
  config_keys <- if (is.list(config)) names(config) else character()
  if (any(grepl("^-T", args) | (group == "--tree" & grepl("(^|,)file=", args))) ||
      any(config_keys %in% c("tree_file", "T"))) {
    stop("The tree of CellCoal is `tree`: remove `-T` (or `--tree file=`, `tree_file`).", call. = FALSE)
  }
  if (root_edge && (any(grepl("^-k", args) | (group == "--tree" & grepl("(^|,)transform=", args))) ||
                    any(config_keys %in% c("transforming_branch_length", "k")))) {
    stop("With `root_edge = TRUE`, the trunk of CellCoal is the root edge of `tree`: remove `-k` ",
         "(or `--tree transform=`, `transforming_branch_length`), or use `root_edge = FALSE`.", call. = FALSE)
  }
  if (any(grepl("^-u", args) | (group == "--mutation" & grepl("(^|,)rate=", args))) ||
      any(config_keys %in% c("mutation_rate", "u"))) {
    warning("The mutation rate of CellCoal has no effect on a given tree: the clock model sets the distances.",
            call. = FALSE)
  }
}

# tip labels that CellCoal reads as cell names
.cellcoal_check_labels <- function(labels) {
  bad <- labels[grepl("[\\s(),:;'\\[\\]]", labels, perl = TRUE) | nchar(labels) > 119 | !nzchar(labels)]
  if (length(bad) > 0) {
    stop("CellCoal cannot read the tip labels ", paste0("\"", utils::head(bad, 3), "\"", collapse = ", "),
         ": use names of at most 119 characters without spaces or ( ) , : ; ' [ ].", call. = FALSE)
  }
  if (anyDuplicated(labels) > 0) stop("The tip labels of `tree` must be unique.", call. = FALSE)
  if ("outgcell" %in% labels) stop("`outgcell` is the outgroup of CellCoal; rename that tip.", call. = FALSE)
}
