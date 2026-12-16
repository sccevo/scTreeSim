# This simulator of lineage barcodes extends the TiDeTree and SciPhy models, i.e.,
# follows a generic editing process with time- and type-dependent editing and silencing rates and dropout probabilties. 
# sim_barcode_nonseq and sim_barcode_seq are special cases.

#' Simulator of generic lineage barcodes
#'
#' @param tree a treedata object of a sampled tree: ultrametric, i.e. all tips
#'   are sampled cells at present (e.g. from [sim_adb_origin_samp()])
#' @param n_barcodes number of barcodes per cell
#' @param n_sites number of target sites per barcode
#' @param edit_rate scalar or length-`n_barcodes` editing rate(s) per barcode, in events per unit of time:
#'   per barcode if `sequential = TRUE`, per site otherwise, where it is the hazard of the single
#'   possible edit (a number is constant in time). Time- and type-dependent rates are described by
#'   [barcode_rate()], with time profiles from [rate_profiles].
#' @param edit_probs numeric vector of length E, summing to 1: the relative
#'   frequencies of the edit outcomes, shared by all barcodes; or a matrix with one row per barcode,
#'   each summing to 1. If named (names or column names), the names are the labels of the
#'   outcomes written to the barcodes (e.g. `c(A = 0.7, T = 0.3)`); otherwise
#'   the outcomes are labelled 1,...,E.
#' @param silencing_rate scalar or length-`n_barcodes` silencing rate(s) (or [barcode_rate()]), racing
#'   against the editing process: the rate at which the entire barcode is silenced
#'   if `sequential = TRUE`, and the rate of each site if `sequential = FALSE`
#' @param dropout_prob scalar or length-`n_barcodes` probability (or [barcode_rate()] with `by_type` only,
#'   which may be `NA` for types not occurring at tips) that a
#'   barcode (if `sequential = TRUE`) or each site (if `sequential = FALSE`) drops out at a tip
#' @param missing_state string marking silenced/dropout barcodes (default "-"),
#'   different from the unedited state "0" and the outcome labels
#' @param sequential if `TRUE` (default), sites are edited left to right (only the leftmost
#'   unedited site is edited, at rate `edit_rate`), and silencing and dropout affect the
#'   whole barcode (SciPhy-like). If `FALSE`, every unedited site is edited independently at rate
#'   `edit_rate`, and silencing and dropout act on each site independently (TiDeTree-like).
#' @param write_as_string if `TRUE` (default), each barcode is returned as one
#'   "_"-separated string per node; if `FALSE`, as a node x site data frame
#' @param clock a clock model, e.g. [clock_strict()] or [clock_relaxed()], drawn once and shared by all
#'   barcodes. It multiplies the rates on each branch, on top of any time profile of [barcode_rate()].
#'   Keep its rate at 1 (the default leaves the rates unchanged) and set the overall level in
#'   `edit_rate`. A spike adds a burst at the division starting a branch, weighted by the time profile at
#'   that division.
#' @param silencing_clock if `TRUE` (default), the clock also multiplies the silencing rate (as in TiDeTree);
#'   if `FALSE`, silencing is not affected by the clock (as in the missing-data model of SciPhy).
#'   Spikes add silencing events at divisions only if `TRUE`.
#'
#' @return if `write_as_string = TRUE`, a data frame with one row per node in the tree and one column
#'   per barcode: \code{node}, \code{barcode_1}, ..., \code{barcode_<n_barcodes>},
#'   each entry a string of `n_sites` positions separated by "_"
#'   (e.g. "0_A_B_0_0"), where "0" = unedited and `missing_state` = silenced/dropout
#'   (every site reads `missing_state` once a barcode is silenced or dropped out).
#'   If `write_as_string = FALSE`, a named list (\code{barcode_1}, ...) with one data frame per barcode,
#'   with one row per node and (character) columns \code{node}, \code{site_1}, ..., \code{site_<n_sites>}.
#'   The attribute `branch_rates` holds the clock rate times multiplier of the
#'   branch ending in each node.
#' @family barcode simulators
#' @seealso [barcode_rate()] and [rate_profiles] for time- and type-dependent rates
#' @export
sim_barcode_generic <- function(tree, n_barcodes, n_sites, edit_rate, edit_probs,
                                silencing_rate = 0, dropout_prob = 0, missing_state = "-", write_as_string = TRUE,
                                sequential = TRUE, clock = clock_strict(), silencing_clock = TRUE) {

  stopifnot(
    isTRUE(write_as_string) || isFALSE(write_as_string),
    isTRUE(sequential) || isFALSE(sequential),
    isTRUE(silencing_clock) || isFALSE(silencing_clock)
  )
  chk <- .check_barcode_inputs(tree, n_barcodes, edit_rate, silencing_rate, dropout_prob, edit_probs,
                               missing_state, clock)
  edit_rate <- chk$edit_rate
  silencing_rate <- chk$silencing_rate
  dropout_prob <- chk$dropout_prob
  edit_probs <- chk$edit_probs
  labels <- chk$labels
  missing_state <- as.character(missing_state)

  times <- .barcode_tree_times(tree)

  # type of each node (by node number), if any rate depends on it; the branch ending in a node
  # has that node's type (the root edge: the root's type)
  # tips are nodes 1..Ntip (all sampled cells, since the tree is ultrametric)
  node_type <- .check_node_types(.node_data(tree), edit_rate, silencing_rate, dropout_prob, times$tips)
  if (!is.null(node_type) && !is.null(dropout_prob$by_type) &&
      any(outer(dropout_prob$base, dropout_prob$by_type[unique(node_type[times$tips]) + 1]) > 1)) {
    stop("`dropout_prob` times `by_type` must not exceed 1.", call. = FALSE)
  }

  # one clock draw for all barcodes
  clock_draw <- .clock_draw(tree, clock)

  codes <- .sim_barcode_codes(times, n_barcodes, n_sites, edit_rate, silencing_rate, dropout_prob,
                              edit_probs, sequential, unname(node_type), clock_draw, silencing_clock)
  out <- .format_barcodes(codes, c("0", labels, missing_state), write_as_string)
  attr(out, "branch_rates") <- attr(codes, "branch_rates")
  out
}


# Checks shared by sim_barcode_generic(), sim_barcode_seq() and sim_barcode_nonseq(); returns the
# normalised rates (barcode_rate objects with one base rate per barcode) and the edit probabilities
# (barcodes x outcomes matrix). `plain = TRUE` for the presets: plain numbers and an edit_probs vector.
.check_barcode_inputs <- function(tree, n_barcodes, edit_rate, silencing_rate, dropout_prob,
                                  edit_probs, missing_state, clock, plain = FALSE) {
  stopifnot(methods::is(tree, "treedata"))
  if (!ape::is.ultrametric(tree@phylo)) {
    stop("`tree` must be ultrametric (a sampled tree with all tips at present).", call. = FALSE)
  }
  if (!inherits(clock, "clock_model")) {
    stop("`clock` must be a clock model (class `clock_model`), e.g. `clock_strict(rate)`.", call. = FALSE)
  }

  if (plain) {
    if (any(vapply(list(edit_rate, silencing_rate, dropout_prob), inherits, logical(1), "barcode_rate"))) {
      stop("`edit_rate`, `silencing_rate` and `dropout_prob` must be numbers here; ",
           "use sim_barcode_generic() for time profiles and types.", call. = FALSE)
    }
  }

  # rates: a number, a per-barcode vector, or (not plain) a barcode_rate() with profiles
  edit_rate <- .as_barcode_rate(edit_rate, n_barcodes, "edit_rate")
  silencing_rate <- .as_barcode_rate(silencing_rate, n_barcodes, "silencing_rate")
  dropout_prob <- .as_barcode_rate(dropout_prob, n_barcodes, "dropout_prob")
  if (dropout_prob$time_given) {
    stop("`dropout_prob` is a probability at the tips and has no time profile.", call. = FALSE)
  }
  if (any(dropout_prob$base > 1)) stop("`dropout_prob` must not exceed 1.", call. = FALSE)

  # edit probabilities as a barcodes x outcomes matrix with the outcome labels as column names (names or
  # column names, otherwise 1, ..., E; the presets always use 1, ..., E): a vector is shared by all
  # barcodes, a matrix has one row per barcode; rows are non-negative and sum to 1
  if (is.matrix(edit_probs)) {
    if (plain) {
      stop("`edit_probs` must be a vector here; use sim_barcode_generic() for one row per barcode.",
           call. = FALSE)
    }
    if (nrow(edit_probs) != n_barcodes) {
      stop("A matrix `edit_probs` needs one row per barcode (`n_barcodes` = ", n_barcodes, ").", call. = FALSE)
    }
    labels <- colnames(edit_probs)
  } else {
    labels <- if (plain) NULL else names(edit_probs)
    edit_probs <- matrix(edit_probs, n_barcodes, length(edit_probs), byrow = TRUE)
  }
  if (!is.numeric(edit_probs) || ncol(edit_probs) < 1 || anyNA(edit_probs) || any(edit_probs < 0)) {
    stop("`edit_probs` must be non-negative numbers.", call. = FALSE)
  }
  if (!isTRUE(all.equal(unname(rowSums(edit_probs)), rep(1, n_barcodes)))) {
    stop("`edit_probs` are relative frequencies of the outcomes, summing to 1 (in each row of a matrix). ",
         "For rates per outcome (e.g. `editRates` of TiDeTree) use `edit_rate = sum(rates)` and ",
         "`edit_probs = rates / sum(rates)`.", call. = FALSE)
  }
  labels <- if (is.null(labels)) as.character(seq_len(ncol(edit_probs))) else labels
  colnames(edit_probs) <- labels
  if (anyNA(labels) || any(labels == "") || anyDuplicated(labels) || any(grepl("_", labels, fixed = TRUE))) {
    stop("Names of `edit_probs` must be unique, non-empty and must not contain \"_\".", call. = FALSE)
  }
  if (length(missing_state) != 1 || is.na(missing_state) ||
      as.character(missing_state) %in% c("0", labels) || grepl("_", missing_state, fixed = TRUE)) {
    stop("`missing_state` must be a single value different from 0 and the edit outcomes, without \"_\".",
         call. = FALSE)
  }
  list(edit_rate = edit_rate, silencing_rate = silencing_rate, dropout_prob = dropout_prob,
       edit_probs = edit_probs, labels = labels)
}

# types of the tree nodes, checked against the `by_type` multipliers of the rates
# (NULL if none of the rates depends on the type). Edit and silencing act on every branch,
# dropout only at the tips, so only the tip types need a (non-NA) dropout multiplier.
.check_node_types <- function(tree_df, edit_rate, silencing_rate, dropout_prob, tip_nodes) {
  rates <- list(edit_rate = edit_rate, silencing_rate = silencing_rate, dropout_prob = dropout_prob)
  if (all(vapply(rates, function(r) is.null(r$by_type), logical(1)))) return(NULL)
  if (!"type" %in% names(tree_df) || anyNA(tree_df$type) || any(tree_df$type < 0) ||
      any(tree_df$type != round(tree_df$type))) {
    stop("`by_type` needs a `type` (0, 1, ...) for every node of the tree.", call. = FALSE)
  }
  node_type <- stats::setNames(tree_df$type, tree_df$node)
  used_types <- list(
    edit_rate = unique(node_type), silencing_rate = unique(node_type),
    dropout_prob = unique(node_type[as.character(tip_nodes)])
  )
  for (name in names(rates)) {
    by_type <- rates[[name]]$by_type
    if (is.null(by_type)) next
    if (length(by_type) <= max(node_type)) {
      stop("`by_type` of `", name, "` must have an entry for every type 0, ..., ", max(node_type), ".", call. = FALSE)
    }
    if (anyNA(by_type[used_types[[name]] + 1])) {
      stop("`by_type` of `", name, "` is NA for a type that occurs where it is used",
           if (name == "dropout_prob") " (the tips)." else " (any node).", call. = FALSE)
    }
  }
  node_type
}

# Nodes 1..N of a treedata object with their `type` (NA if missing), if the tree has types
.node_data <- function(tree) {
  node <- seq_len(length(tree@phylo$tip.label) + tree@phylo$Nnode)
  if (!"type" %in% names(tree@data)) return(data.frame(node = node))
  data.frame(node = node, type = tree@data$type[match(node, tree@data$node)])
}


# Branches of a tree for the barcode simulators: the time since the origin at the start (t0) and end (t1)
# of the branch ending in each node, the branches in preorder (parent before child, by the topology
# rather than by heights, which tie on zero-length branches) and the tips.
# The root edge is the branch ending in the root; the origin is the tree height plus the root edge.
.barcode_tree_times <- function(tree) {
  phy <- tree@phylo
  root <- length(phy$tip.label) + 1L
  root_edge <- if (is.null(phy$root.edge)) 0 else phy$root.edge
  t1 <- ape::node.depth.edgelength(phy) + root_edge
  origin <- max(t1)
  if (!is.null(phy$origin) && !isTRUE(all.equal(phy$origin, origin))) {
    warning("`tree@phylo$origin` differs from the tree height plus root edge; the latter is used.", call. = FALSE)
  }
  edge <- ape::reorder.phylo(phy, order = "cladewise")$edge
  t0 <- numeric(length(t1))
  t0[edge[, 2]] <- t1[edge[, 1]]
  t0[root] <- min(0, root_edge)
  list(t0 = t0, t1 = t1, origin = origin, parent = c(0L, edge[, 1]), child = c(root, edge[, 2]),
       tips = seq_along(phy$tip.label))
}


# Simulates the barcodes of every node with the C++ engine (src/sim_barcodes.cpp), shared by all
# barcode simulators. Rates are barcode_rate() objects with one base rate per barcode; node_type is
# the type of each node (NULL: no type-dependent rates).
# Returns an integer array nodes x sites x barcodes of states:
# 0 = unedited, 1..E = edit outcome, E + 1 = silenced or dropped out.
#
# `clock_draw` (from .clock_draw()) multiplies the editing rate of each branch by its clock rate
# and adds its spike; silencing follows the clock only if `silencing_clock`. The clock rate of each node
# is attached to the result as the attribute `branch_rates`.
.sim_barcode_codes <- function(times, n_barcodes, n_sites, edit_rate, silencing_rate, dropout_prob,
                               edit_probs, sequential, node_type = NULL, clock_draw,
                               silencing_clock = TRUE) {
  multiplier <- function(rate, nodes) {
    if (is.null(rate$by_type)) rep(1, length(nodes)) else rate$by_type[node_type[nodes] + 1]
  }
  nodes <- seq_along(times$t1)
  # one row of outcome probabilities per barcode
  if (!is.matrix(edit_probs)) edit_probs <- matrix(edit_probs, n_barcodes, length(edit_probs), byrow = TRUE)
  edit_clock_draw <- clock_draw
  silencing_clock_draw <- if (silencing_clock) clock_draw else list(rate = 1, spike = 0)
  codes <- sim_barcodes_cpp(
    times$parent, times$child, times$tips, as.integer(n_barcodes), as.integer(n_sites), sequential,
    edit_rate$base,
    .rate_process(edit_rate, times$t0, times$t1, multiplier(edit_rate, nodes), edit_clock_draw$rate, edit_clock_draw$spike),
    silencing_rate$base,
    .rate_process(silencing_rate, times$t0, times$t1, multiplier(silencing_rate, nodes),
                  silencing_clock_draw$rate, silencing_clock_draw$spike),
    dropout_prob$base, multiplier(dropout_prob, times$tips), edit_probs
  )
  attr(codes, "branch_rates") <- clock_draw$rate
  codes
}


# Output of sim_barcode_generic() and sim_barcode_seq() from the state array of .sim_barcode_codes():
# `states` are the labels of the states 0, 1..E, E + 1. If `integer_missing` is a number, the
# data frames are integer, with the missing state relabelled to it.
.format_barcodes <- function(codes, states, write_as_string, integer_missing = NULL) {
  n_nodes <- dim(codes)[1]
  n_sites <- dim(codes)[2]
  n_barcodes <- dim(codes)[3]
  barcode_names <- paste0("barcode_", seq_len(n_barcodes))
  if (write_as_string) {
    strings <- lapply(seq_len(n_barcodes), function(bc) {
      do.call(paste, c(lapply(seq_len(n_sites), function(s) states[codes[, s, bc] + 1L]), sep = "_"))
    })
    names(strings) <- barcode_names
    return(data.frame(node = seq_len(n_nodes), strings))
  }
  out <- lapply(seq_len(n_barcodes), function(bc) {
    if (is.null(integer_missing)) {
      m <- matrix(states[codes[, , bc] + 1L], n_nodes, n_sites)
    } else {
      m <- codes[, , bc, drop = FALSE]
      dim(m) <- c(n_nodes, n_sites)
      m[m == length(states) - 1L] <- as.integer(integer_missing)
    }
    colnames(m) <- paste0("site_", seq_len(n_sites))
    data.frame(node = seq_len(n_nodes), m, stringsAsFactors = FALSE)
  })
  names(out) <- barcode_names
  out
}
