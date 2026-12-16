#' TiDeTree-compatible simulator of lineage barcodes with independent targets
#'
#' Simulates barcodes under the edit-and-silencing model of the BEAST2 package TiDeTree:
#' Seidel, S., Stadler, T. (2022) TiDeTree: a Bayesian phylogenetic framework to estimate single-cell trees and population dynamic parameters from genetic lineage tracing data. Proc. R. Soc. B, 289 (1986): 20221844. https://doi.org/10.1098/rspb.2022.1844
#'
#' Each target site evolves as a continuous-time Markov chain with three fates:
#' staying unedited, transitioning to one of E edit outcomes, or being silenced.
#' Silencing acts at rate `silencing_rate` at all times, scaled by the clock like editing;
#' only editing is restricted to the editing window. At the end of the process, targets may drop out.
#'
#' The clock rate and `edit_rate` only appear as a product: keep the clock rate at 1 and set the level in
#' `edit_rate`. A rate vector gives each target its own rate (like a rate multiplier per partition).
#' For time profiles, cell types, silencing that does not follow the clock or outcome frequencies per
#' target, see [sim_barcode_generic()].
#'
#' @param tree a treedata object of a sampled tree: ultrametric, i.e. all tips
#'   are sampled cells at present (e.g. from [sim_adb_origin_samp()])
#' @param n_targets number of independent target sites
#' @param edit_rate scalar or length-`n_targets` rate(s) per target, per unit of time, of the single
#'   possible edit
#' @param edit_probs numeric vector of length E, summing to 1: the relative frequencies of the edit outcomes 1,...,E
#' @param edit_height start of the editing window, as a time before the present;
#'   defaults to the origin of the tree (the root plus the root edge, if any)
#' @param edit_duration length of the editing window; targets can be edited
#'   between \code{edit_height} and \code{edit_height - edit_duration} before the present;
#'   defaults to \code{edit_height}, i.e. editing from the start of the window until the present
#' @param silencing_rate scalar or length-`n_targets` silencing rate(s) per target, per unit of time and
#'   scaled by the clock; 0 (default) = no silencing
#' @param dropout_prob scalar or length-`n_targets` probability that a target is missing at a tip;
#'   0 (default) = no dropout
#' @param missing_state value marking silenced/dropout targets,
#'   defaults to the integer `E + 1` (`E = length(edit_probs)`). Either a whole number or a string
#'   (e.g. "-"), different from the unedited state 0 and the edit outcomes 1,...,E, and without "_".
#'   The target columns are integer if `missing_state` is numeric, and character otherwise.
#' @param clock a clock model, e.g. [clock_strict()] or [clock_relaxed()], drawn once and shared by all
#'   targets; it multiplies the editing and silencing rates on each branch, as in TiDeTree. Keep its rate
#'   at 1 (the default leaves the rates unchanged) and set the overall level in `edit_rate`.
#'
#' @return a data frame with one row per node in the tree and one column
#'   per target: \code{node}, \code{site_1}, ..., \code{site_<n_targets>}, values
#'   0 = unedited, 1..E = edit outcome, `missing_state` = silenced/dropout.
#'   The attribute `branch_rates` holds the clock rate times multiplier of the branch ending in each node.
#' @seealso [sim_barcode_generic()], [clock_strict()]
#' @family barcode simulators
#' @export
# The likelihood of TiDeTree accepts a branch rate model (`clock`), which scales editing and silencing.
sim_barcode_nonseq <- function(tree, n_targets, edit_rate, edit_probs,
                               edit_height = NULL, edit_duration = NULL,
                               silencing_rate = 0, dropout_prob = 0,
                               missing_state = length(edit_probs) + 1L, clock = clock_strict()) {

  chk <- .check_barcode_inputs(tree, n_targets, edit_rate, silencing_rate, dropout_prob, edit_probs,
                               missing_state, clock, plain = TRUE)
  times <- .barcode_tree_times(tree)

  # default editing window: from the origin (or the root) until the present
  if (is.null(edit_height)) edit_height <- times$origin
  if (is.null(edit_duration)) edit_duration <- edit_height
  stopifnot(is.numeric(edit_height), is.numeric(edit_duration), edit_duration >= 0)
  # the window as time since the origin
  window_start <- times$origin - edit_height
  window_end <- window_start + edit_duration
  if (min(window_end, times$origin) <= max(window_start, 0)) {
    warning("The editing window does not overlap the tree (time 0 to ", format(times$origin),
            " since the origin): no edits will occur.", call. = FALSE)
  }
  n_targets <- as.integer(n_targets)
  E <- ncol(chk$edit_probs)

  # the generic simulator with one barcode of a single site per target, edited inside the window
  # and silenced at a constant rate
  edit <- barcode_rate(chk$edit_rate$base, time = rate_window(window_start, window_end))
  codes <- .sim_barcode_codes(times, n_targets, 1L, edit, chk$silencing_rate, chk$dropout_prob,
                              chk$edit_probs, sequential = FALSE, clock_draw = .clock_draw(tree, clock),
                              silencing_clock = TRUE)

  # nodes x targets; the silenced code E + 1 is relabelled to missing_state
  state_mat <- codes[, 1, , drop = TRUE]
  dim(state_mat) <- dim(codes)[c(1, 3)]
  if (is.character(missing_state)) {
    state_mat[] <- as.character(state_mat)
    state_mat[state_mat == as.character(E + 1L)] <- missing_state
  } else {
    state_mat[state_mat == E + 1L] <- as.integer(missing_state)
  }

  out <- data.frame(node = seq_len(nrow(state_mat)))
  for (site in seq_len(n_targets)) out[[paste0("site_", site)]] <- state_mat[, site]
  attr(out, "branch_rates") <- attr(codes, "branch_rates")
  out
}
