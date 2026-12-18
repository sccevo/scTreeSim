# Information content of the sequences, on a cells x sites matrix of states.

# States of the nodes as one character matrix (nodes x sites, rownames = node ids) per sequence:
# columns barcode_k ("_"-separated sites), binary_k (one character per site) or site_k (one matrix, "targets")
.state_matrices <- function(tree, x, nodes = c("tips", "all")) {
  nodes <- match.arg(nodes)
  ids <- seq_len(if (nodes == "tips") ape::Ntip(tree@phylo) else ape::Ntip(tree@phylo) + tree@phylo$Nnode)
  x <- x[match(ids, x$node), , drop = FALSE]
  split_col <- function(prefix, sep) {
    cols <- grep(paste0("^", prefix), names(x), value = TRUE)
    stats::setNames(lapply(cols, function(col) do.call(rbind, strsplit(as.character(x[[col]]), sep, fixed = TRUE))), cols)
  }
  mats <- c(split_col("barcode_", "_"), split_col("binary_", ""))
  if (length(mats) == 0) {
    sites <- grep("^site_", names(x))
    if (length(sites) == 0) stop("`x` has no columns barcode_1, binary_1 or site_1, ...", call. = FALSE)
    mats <- list(targets = as.matrix(x[sites]))
  }
  lapply(mats, function(m) {
    m[] <- as.character(m)
    dimnames(m) <- list(ids, NULL)
    m
  })
}

.state_matrix <- function(tree, x, nodes = c("tips", "all")) {
  do.call(cbind, unname(.state_matrices(tree, x, match.arg(nodes))))
}

.hamming <- function(m, labels = rownames(m)) {
  d <- if (nrow(m) < 2) stats::as.dist(matrix(0, nrow(m), nrow(m))) else ape::dist.gene(m, method = "percentage")
  attr(d, "Labels") <- labels
  d
}

.entropy <- function(counts) {
  p <- counts[counts > 0] / sum(counts)
  0 - sum(p * log2(p))
}

#' Information content of simulated sequences
#'
#' Statistics of the cells (tips) that say how well the sequences tell them apart. They work on the
#' output of the barcode simulators (strings, \code{write_as_string = TRUE}) and of
#' \code{\link{sim_binary}}. The sequences of a cell are taken together and a missing site is a state
#' like the others. \code{cell_distances} subsamples the cells when there are more than
#' \code{max_cells}.
#'
#' @param tree a treedata object
#' @param x the output of a sequence simulator
#' @param bc the output of a barcode simulator
#' @param missing_state the state of a missing site
#' @param max_cells largest number of cells for the distances; \code{NULL} uses all
#' @param seed seed of the subsample
#' @param by \code{"outcome"}: the edit outcomes with their number and proportion of the edited sites;
#'   \code{"cell"}: the number of cells with each number of unedited, edited and missing sites;
#'   \code{"barcode"}: the proportions of unedited, edited and missing sites of each barcode
#'
#' \code{barcode_events} lists the edits along the branches of the tree: the node at the end of the branch,
#' the site and the outcome.
#'
#' @return \code{cell_distances}: the Hamming distances (proportion of differing sites) as a
#'   \code{dist}. \code{cell_diversity}: a list with the number and proportion of unique sequences,
#'   the mean and maximum number of cells per sequence, and the entropy of the sites (bits) and of the
#'   sequences (relative to its maximum). \code{barcode_tally}: a tibble. \code{barcode_over_time}: a
#'   tibble with the time since the origin and the numbers of unedited, edited and missing sites
#'   of every node, internal nodes included.
#' @name sequence_information
NULL

#' @rdname sequence_information
#' @export
cell_distances <- function(tree, x, max_cells = 500, seed = NULL) {
  sub <- .subsample_cells(tree, max_cells, seed)
  m <- .state_matrix(sub$tree, .rekey_cells(x, sub$keep))
  .hamming(m, sub$tree@phylo$tip.label)
}

#' @rdname sequence_information
#' @export
cell_diversity <- function(tree, x) {
  m <- .state_matrix(tree, x)
  n <- nrow(m)
  counts <- table(do.call(paste, c(as.data.frame(m, stringsAsFactors = FALSE), sep = "|")))
  list(n_cells = n, n_unique = length(counts), unique_frac = length(counts) / n,
       mean_shared = n / length(counts), max_shared = max(counts),
       site_entropy = mean(apply(m, 2, function(s) .entropy(table(s)))),
       pattern_entropy = if (n > 1) .entropy(counts) / log2(n) else NA_real_)
}

#' @rdname sequence_information
#' @export
barcode_tally <- function(tree, bc, missing_state = "-", by = c("outcome", "cell", "barcode")) {
  by <- match.arg(by)
  if (by == "barcode") {
    mats <- .state_matrices(tree, bc)
    missing <- as.character(missing_state)
    return(tibble::tibble(barcode = factor(rep(names(mats), each = 3), names(mats)),
                          state = factor(rep(c("unedited", "edited", "missing"), length(mats)), c("unedited", "edited", "missing")),
                          fraction = unlist(lapply(mats, function(m) c(mean(m == "0"), mean(m != "0" & m != missing), mean(m == missing))))))
  }
  m <- .state_matrix(tree, bc)
  missing <- m == as.character(missing_state)
  edited <- m != "0" & !missing
  if (by == "outcome") {
    counts <- sort(table(m[edited]), decreasing = TRUE)
    return(tibble::tibble(outcome = as.character(names(counts)), n = as.integer(counts), fraction = as.numeric(counts) / sum(counts)))
  }
  if (by == "cell") {
    states <- list(unedited = rowSums(m == "0"), edited = rowSums(edited), missing = rowSums(missing))
    tibble::tibble(state = factor(rep(names(states), each = ncol(m) + 1), names(states)),
                   n_sites = rep(0:ncol(m), 3),
                   n_cells = unlist(lapply(states, function(k) tabulate(k + 1L, ncol(m) + 1L))))
  }
}

#' @rdname sequence_information
#' @export
barcode_over_time <- function(tree, bc, missing_state = "-") {
  m <- .state_matrix(tree, bc, "all")
  node <- as.integer(rownames(m))
  rownames(m) <- NULL
  tibble::tibble(node = node, time = .barcode_tree_times(tree)$t1[node], is_tip = node <= ape::Ntip(tree@phylo),
                 unedited = rowSums(m == "0"), edited = rowSums(m != "0" & m != as.character(missing_state)),
                 missing = rowSums(m == as.character(missing_state)))
}

#' @rdname sequence_information
#' @export
barcode_events <- function(tree, bc, missing_state = "-") {
  m <- .state_matrix(tree, bc, "all")
  edge <- tree@phylo$edge
  hit <- which(m[edge[, 1], , drop = FALSE] == "0" & m[edge[, 2], , drop = FALSE] != "0" &
                 m[edge[, 2], , drop = FALSE] != as.character(missing_state), arr.ind = TRUE)
  tibble::tibble(node = edge[hit[, "row"], 2], site = unname(hit[, "col"]), outcome = m[cbind(edge[hit[, "row"], 2], hit[, "col"])])
}
