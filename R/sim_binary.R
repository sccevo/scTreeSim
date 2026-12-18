#' Binary sequence evolution along a tree
#'
#' Simulates one or more binary sequences along a fixed tree under a 2-state substitution model,
#' with optional false positive/negative error at the tips. Each site evolves independently with
#' transition matrix \eqn{P(d) = \exp(Qd)}, where \eqn{d} is the evolutionary distance of a
#' branch under the clock model and \eqn{Q} is scaled to one expected substitution per site per
#' unit of distance.
#'
#' The binary model is adapted from the BEAST2 package phylonco:
#' Chen, K., Moravec, J. C., Gavryushkin, A., Welch, D., & Drummond, A. J. (2022).
#' Accounting for errors in data improves divergence time estimates in single-cell cancer evolution.
#' Molecular Biology and Evolution, 39(8), msac143.
#'
#' @param tree a treedata object
#' @param n_sites number of binary sites per sequence
#' @param n_sequences number of independent sequences per node
#' @param lambda rate of back-mutation 1 -> 0 relative to mutation 0 -> 1, i.e.
#'   \eqn{Q = [-1, 1; \lambda, -\lambda]} before scaling; length 1 or `n_sequences`
#' @param origin_seq optional vector of 0s and 1s of length `n_sites`, the sequence at the origin;
#'   `NULL` (default) = drawn from the equilibrium of each sequence
#' @param clock a clock model, e.g. [clock_strict()], drawn once and shared by all sequences;
#'   `NULL` = use the `distance` column of `tree` (see [clock_tree()])
#' @param site a site model for rate variation across sites, see [site_gamma()], with the rates drawn
#'   per sequence; `NULL` (default) = all sites evolve at the same rate
#' @param alpha false positive probability (P(observed 1 | true 0))
#' @param beta false negative probability (P(observed 0 | true 1))
#' @param write_as_string if `TRUE` (default), each sequence is returned as one string per node;
#'   if `FALSE`, as a node x site data frame
#'
#' @return if `write_as_string = TRUE`, a data frame with one row per node and one column per
#'   sequence: `node`, `binary_1`, ..., `binary_<n_sequences>`. Each entry is a string of `n_sites`
#'   characters "0"/"1".
#'   If `write_as_string = FALSE`, a named list (`binary_1`, ...) with one data frame per sequence,
#'   with one row per node and columns `node`, `site_1`, ..., `site_<n_sites>` (integer 0/1).
#'   With a `site` model, the attribute `site_rates` holds the rate of every site, one vector per
#'   sequence.
#' @seealso [clock_strict()], [clock_relaxed()], [spike()] for clock models, [clock_tree()] to store
#'   and reuse a clock draw, and `vignette("simulate_binary")`
#' @export
sim_binary <- function(tree, n_sites, n_sequences = 1, lambda = 1, origin_seq = NULL,
                       clock = clock_strict(), site = NULL, alpha = 0, beta = 0, write_as_string = TRUE) {
  stopifnot(methods::is(tree, "treedata"))
  stopifnot(n_sites >= 1L, n_sequences >= 1L)
  stopifnot(is.numeric(lambda), length(lambda) %in% c(1, n_sequences), all(lambda > 0))
  stopifnot(is.null(clock) || inherits(clock, "clock_model"))
  stopifnot(is.null(site) || inherits(site, "site_model"))
  stopifnot(alpha >= 0, alpha <= 1, beta >= 0, beta <= 1)
  stopifnot(is.logical(write_as_string), length(write_as_string) == 1, !is.na(write_as_string))
  lambda <- rep_len(lambda, n_sequences)

  if (!is.null(origin_seq)) {
    stopifnot(length(origin_seq) == n_sites, all(origin_seq %in% c(0L, 1L)))
  }

  # one clock draw for all sequences
  if (!is.null(clock)) tree <- clock_tree(tree, clock)
  d <- .node_distances(tree)

  # edges in cladewise order, so every parent is simulated before its children; the root edge
  # comes first, from the origin (parent 0)
  edges <- ape::reorder.phylo(tree@phylo, order = "cladewise")$edge
  n_tips <- ape::Ntip(tree@phylo)
  root <- n_tips + 1L
  nodes <- tibble::as_tibble(tree)$node

  # one sites x nodes raw matrix of states 0/1 per sequence (see src/sim_binary.cpp)
  seqs <- lapply(lambda, function(lam) {
    start <- if (is.null(origin_seq)) stats::rbinom(n_sites, 1, .binary_pi(lam)[2]) else origin_seq
    start <- as.integer(start)
    evolve <- function(start, d) {
      sim_binary_cpp(c(0L, edges[, 1]), c(root, edges[, 2]), d, start, lam)
    }
    states <- if (is.null(site)) {
      evolve(start, d)
    } else {
      .simulate_by_class(site, n_sites, length(d), function(sites, rate) evolve(start[sites], rate * d))
    }
    # error is a measurement effect at the tips, after all sites have evolved
    add_error_binary_cpp(states, n_tips, alpha, beta)
  })
  names(seqs) <- paste0("binary_", seq_len(n_sequences))

  out <- if (write_as_string) {
    data.frame(node = nodes, lapply(seqs, binary_format_cpp, nodes, TRUE))
  } else {
    lapply(seqs, function(states) {
      m <- binary_format_cpp(states, nodes, FALSE)
      colnames(m) <- paste0("site_", seq_len(n_sites))
      data.frame(node = nodes, m)
    })
  }
  if (!is.null(site)) attr(out, "site_rates") <- lapply(seqs, attr, "site_rates")
  out
}

# equilibrium frequencies of states 0 and 1
.binary_pi <- function(lambda) {
  c(lambda / (lambda + 1), 1 / (lambda + 1))
}
