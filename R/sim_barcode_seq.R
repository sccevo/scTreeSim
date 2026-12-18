#' SciPhy-compatible simulator of sequentially edited lineage barcodes
#'
#' Simulates barcodes under the model of the BEAST2 package SciPhy:
#' Seidel, S., Zwaans, A., Regalado, S. et al. (2026) SciPhy: A Bayesian phylogenetic framework using sequential genetic lineage tracing data. Nat Commun, 17, 7398. https://doi.org/10.1038/s41467-026-73377-6
#'
#' Sites are edited from left to right: the next unedited site is edited at rate `edit_rate`
#' (a Poisson process, absorbing once all `n_sites` sites are edited), and the outcome is drawn from
#' `edit_probs`. As in the missing-data model of SciPhy, a barcode can also be silenced: at rate
#' `silencing_rate`, per unit of time and not scaled by the clock, the whole barcode is lost, which is
#' inherited by all descendants and races against editing. At the tips, a barcode drops out with
#' probability `dropout_prob`.
#'
#' The clock rate and `edit_rate` only appear as a product: keep the clock rate at 1 and set the level in
#' `edit_rate`. A rate vector gives each barcode its own rate (like a rate multiplier per partition).
#' For time profiles, cell types, silencing that follows the clock or outcome frequencies per barcode,
#' see [sim_barcode_generic()].
#'
#' @param tree a treedata object of a sampled tree: ultrametric, i.e. all tips
#'   are sampled cells at present (e.g. from [sim_adb_origin_samp()])
#' @param n_barcodes number of barcodes per cell
#' @param n_sites number of target sites per barcode
#' @param edit_rate scalar or length-`n_barcodes` editing rate(s) per barcode, in events per unit of
#'   time, at which the next free site is edited
#' @param edit_probs numeric vector of length E, summing to 1: the relative
#'   frequencies of the edit outcomes 1,...,E
#' @param silencing_rate scalar or length-`n_barcodes` rate(s) at which an entire barcode is silenced,
#'   per unit of time and not scaled by the clock, racing against the editing process
#' @param dropout_prob scalar or length-`n_barcodes` probability that a
#'   barcode is missing at a tip
#' @param missing_state value marking silenced/dropout barcodes, 
#'   defaults to the integer `E + 1` (`E = length(edit_probs)`).
#'   Either a whole number or a string (e.g. "-"), different from the unedited
#'   state 0 and the edit outcomes 1, ..., E, and without "_" (the separator of the barcode strings).
#' @param clock a clock model, e.g. [clock_strict()] or [clock_relaxed()], drawn once and shared by all
#'   barcodes; it multiplies the editing rate on each branch. Keep its rate at 1 (the default leaves the
#'   rates unchanged) and set the overall level in `edit_rate`. As in the missing-data model of SciPhy,
#'   silencing is not affected by the clock: `silencing_rate` is per unit of time.
#' @param write_as_string if `TRUE` (default), each barcode is returned as one
#'   "_"-separated string per node; if `FALSE`, as a node x site data frame
#'
#' @return if `write_as_string = TRUE`, a data frame with one row per node in the tree and one column
#'   per barcode: \code{node}, \code{barcode_1}, ..., \code{barcode_<n_barcodes>},
#'   each entry a string of `n_sites` positions separated by "_" (e.g. "0_2_1_0_0"), 
#'   where 0 = unedited, 1...E = edit outcome and `missing_state` = silenced/dropout.
#'   If `write_as_string = FALSE`, a named list (\code{barcode_1}, ...) with one data frame per barcode, 
#'   with one row per node and columns \code{node}, \code{site_1}, ..., \code{site_<n_sites>}.
#'   The attribute `branch_rates` holds the clock rate times multiplier of the branch ending in each node.
#' @seealso [sim_barcode_generic()], [clock_strict()]
#' @family barcode simulators
#' @export
# The likelihood of SciPhy accepts a branch rate model (`clock`); its own simulator ignores it.
sim_barcode_seq <- function(tree, n_barcodes, n_sites, edit_rate, edit_probs,
                            silencing_rate = 0, dropout_prob = 0, missing_state = length(edit_probs) + 1L, write_as_string = TRUE,
                            clock = clock_strict()) {

  chk <- .check_barcode_inputs(tree, n_barcodes, edit_rate, silencing_rate, dropout_prob, edit_probs,
                               missing_state, clock, plain = TRUE)
  numeric_states <- is.numeric(missing_state)
  E <- ncol(chk$edit_probs)

  # the generic simulator with sequential editing and constant rates
  codes <- .sim_barcode_codes(.barcode_tree_times(tree), n_barcodes, n_sites, chk$edit_rate,
                              chk$silencing_rate, chk$dropout_prob, chk$edit_probs,
                              sequential = TRUE, clock_draw = .clock_draw(tree, clock),
                              silencing_clock = FALSE)
  out <- .format_barcodes(codes, c("0", seq_len(E), as.character(missing_state)), write_as_string,
                          integer_missing = if (numeric_states) missing_state)
  attr(out, "branch_rates") <- attr(codes, "branch_rates")
  out
}
