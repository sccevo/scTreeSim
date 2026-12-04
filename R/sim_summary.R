# Summary statistics of the simulated layers. Every function returns the numbers as a list (`stats`) and the text
# that the Shiny app shows (`text`), as an object of class "sim_summary": print() and format() give the text.

.sim_summary <- function(stats, text) {
  structure(list(stats = stats, text = text), class = "sim_summary")
}

#' @export
print.sim_summary <- function(x, ...) {
  cat(x$text, sep = "\n")
  invisible(x)
}

#' @export
format.sim_summary <- function(x, ...) {
  paste(x$text, collapse = "\n")
}

#' Summary statistics of the simulated layers
#'
#' Quick sanity checks of a simulated tree and of the layers on top of it, which
#' are also what the Shiny app (\code{\link{launch_gui}}) reports as text. Every
#' function returns an object of class \code{sim_summary}: a list with the numbers
#' (\code{stats}) and the text (\code{text}). \code{print()} shows the text and
#' \code{format()} gives it as one string.
#'
#' @param tree a treedata object, from \code{\link{sim_adb_ntaxa_samp}} or
#'   \code{\link{sim_adb_origin_samp}} (with the distances of a clock for the
#'   mutations and the binary trait: see \code{\link{clock_tree}})
#' @param snv the output of \code{\link{sim_gt16_nt_diploid}}: a list with the data
#'   frames \code{true} and \code{observed}, in either format
#' @param bin the output of \code{\link{sim_binary}}
#' @param true optionally, the output of \code{\link{sim_binary}} without error
#'   (same seed, \code{alpha = 0} and \code{beta = 0}), to report the sites flipped
#'   by the error
#' @param bc the output of \code{\link{sim_barcode_seq}},
#'   \code{\link{sim_barcode_nonseq}} or \code{\link{sim_barcode_generic}}
#' @param missing_state the state of a missing barcode site (\code{"-"} for
#'   \code{sim_barcode_generic}, the number of edit outcomes plus one for the others)
#' @param max_cells,seed for the barcodes and the binary sequences: the Hamming distances between
#'   cells (see \code{\link{cell_distances}}) are computed on a random subsample of at most
#'   \code{max_cells} cells (\code{NULL}: all), chosen with \code{seed}
#' @param expr the expression of the genes on the tree, from
#'   \code{\link{sim_expression_matrix}}
#' @param gene_params the table of true parameters of the genes, from
#'   \code{\link{sim_gene_params}} or \code{\link{gene_params_from_table}} (for the
#'   counts, the table that \code{\link{sim_count_params}} returns, which has
#'   \code{phi})
#' @param counts the counts, a matrix with one row per gene and one column per cell
#'   (as in the app: \code{t()} of the output of
#'   \code{\link{sim_expression_counts_matrix}} without its \code{node} and
#'   \code{type} columns)
#' @param size_factor optionally, the true size factors of the cells, to compare
#'   with those that the totals of the counts give
#' @param shift optionally, the level shift of the calibration of
#'   \code{\link{sim_count_params}}
#'
#' @return an object of class \code{sim_summary}
#' @name sim_summary
#' @examples
#' set.seed(1)
#' tree <- sim_adb_ntaxa_samp(20, scale = c(0.2, 0.2), shape = c(5, 5), death_prob = c(0.05, 0.05),
#'                            asym_trans_prob = matrix(c(0, 0, 0.2, 0), 2),
#'                            sym_trans_prob = matrix(c(0.8, 0, 0, 1), 2), collapse = FALSE)
#' summarize_tree(tree)
#' summarize_tree(tree)$stats$height
NULL

#' @rdname sim_summary
#' @export
summarize_tree <- function(tree) {
  stopifnot(methods::is(tree, "treedata"))
  tips <- tree@data$status == 1
  by_type <- table(tree@data$type[tips])
  stats <- list(n_tips = length(tree@phylo$tip.label), n_internal = tree@phylo$Nnode,
                height = max(ape::node.depth.edgelength(tree@phylo)), tips_by_type = by_type)
  text <- c(sprintf("Tips: %d   Internal nodes: %d   Height: %.3f", stats$n_tips, stats$n_internal, stats$height),
            sprintf("Tips by type: %s", paste(names(by_type), by_type, sep = " = ", collapse = ", ")))
  .sim_summary(stats, text)
}

#' @rdname sim_summary
#' @export
summarize_snv <- function(tree, snv) {
  true <- .allele_matrices(tree, snv, "true")
  obs <- .allele_matrices(tree, snv, "observed")
  het <- true$allele1 != true$allele2
  genotype <- matrix(paste0(true$allele1, true$allele2), nrow(true$allele1))
  variable <- sum(apply(genotype, 2, function(x) length(unique(x)) > 1))
  changed <- true$allele1 != obs$allele1 | true$allele2 != obs$allele2
  stats <- list(n_cells = nrow(genotype), n_sites = ncol(genotype), heterozygous = mean(het),
                variable_sites = variable, changed_by_error = mean(changed))
  text <- c(sprintf("Cells: %d   Sites: %d", stats$n_cells, stats$n_sites),
            sprintf("Heterozygous sites in the cells (true): %.1f%%", 100 * stats$heterozygous),
            sprintf("Sites that differ between cells (true): %d of %d", variable, stats$n_sites),
            sprintf("Genotypes changed by the error: %.1f%%", 100 * stats$changed_by_error))
  .sim_summary(stats, text)
}

#' @rdname sim_summary
#' @export
summarize_binary <- function(tree, bin, true = NULL, max_cells = 500, seed = 1) {
  cols <- grep("^binary_", names(bin), value = TRUE)
  if (length(cols) == 0) stop("`bin` has no columns binary_1, binary_2, ...", call. = FALSE)
  mats <- .state_matrices(tree, bin)
  n_sites <- ncol(mats[[1]])
  text <- sprintf("Cells: %d   Sequences: %d   Sites per sequence: %d", nrow(mats[[1]]), length(cols), n_sites)
  sequences <- list()
  for (col in cols) {
    m <- mats[[col]]
    sequences[[col]] <- list(proportion_1 = mean(m == "1"), variable_sites = sum(apply(m, 2, function(x) length(unique(x)) > 1)))
    text <- c(text, sprintf("%s: %.1f%% of the sites are 1; %d sites differ between cells", col,
                            100 * sequences[[col]]$proportion_1, sequences[[col]]$variable_sites))
  }
  flipped <- NULL
  if (!is.null(true)) {
    flipped <- mean(mats[[cols[1]]] != .state_matrices(tree, true)[[cols[1]]])
    text <- c(text, sprintf("Sites flipped by the error: %.1f%%", 100 * flipped))
  }
  info <- .information_summary(tree, bin, max_cells, seed)
  .sim_summary(c(list(n_cells = nrow(mats[[1]]), n_sequences = length(cols), n_sites = n_sites,
                      sequences = sequences, flipped_by_error = flipped), info$stats), c(text, info$text))
}

#' @rdname sim_summary
#' @export
summarize_barcodes <- function(tree, bc, missing_state = "-", max_cells = 500, seed = 1) {
  mats <- .state_matrices(tree, bc)
  text <- sprintf("Cells: %d", nrow(mats[[1]]))
  barcodes <- list()
  for (nm in names(mats)) {
    m <- mats[[nm]]
    barcodes[[nm]] <- list(unedited = mean(m == "0"), edited = mean(m != "0" & m != as.character(missing_state)),
                           missing = mean(m == as.character(missing_state)))
  }
  # saturation: the share of the observed sites that is edited (1: no site can be edited any more)
  all_sites <- do.call(cbind, unname(mats))
  saturation <- sum(all_sites != "0" & all_sites != as.character(missing_state)) / sum(all_sites != as.character(missing_state))
  info <- .information_summary(tree, bc, max_cells, seed)
  ev <- .event_summary(tree, bc, missing_state)
  .sim_summary(c(list(n_cells = nrow(all_sites), barcodes = barcodes, saturation = saturation), info$stats, ev$stats),
               c(text, sprintf("Saturation: %.1f%% of the observed sites are edited", 100 * saturation), info$text, ev$text))
}

# Edits on the internal branches (only they can be recovered from the cells) and the edits that recur
.event_summary <- function(tree, bc, missing_state) {
  ev <- barcode_events(tree, bc, missing_state)
  child <- tree@phylo$edge[, 2]
  internal <- child[child > ape::Ntip(tree@phylo)]
  with_edit <- sum(unique(ev$node) %in% internal)
  pairs <- table(ev$site, ev$outcome)
  recurrent <- if (nrow(ev) > 0) 1 - sum(pairs > 0) / nrow(ev) else NA_real_
  effective <- if (nrow(ev) > 0) 2^.entropy(table(ev$outcome)) else NA_real_
  stats <- list(branches = list(internal = length(internal), with_edit = with_edit),
                events = list(n = nrow(ev), recurrent = recurrent, effective_outcomes = effective))
  text <- c(sprintf("Internal branches with at least one edit: %.1f%% (%d of %d)", 100 * with_edit / max(length(internal), 1),
                    with_edit, length(internal)),
            if (nrow(ev) == 0) "Edit events: none" else
              sprintf("Edit events: %d, of which %.1f%% repeat an outcome at a site where it arose in another lineage (effective number of outcomes %.1f)",
                      nrow(ev), 100 * recurrent, effective))
  list(stats = stats, text = text)
}

# Pairwise distances and diversity of the cells of a layer, as the stats and the text lines of the summaries
.information_summary <- function(tree, x, max_cells, seed) {
  d <- cell_distances(tree, x, max_cells, seed)
  div <- cell_diversity(tree, x)
  distances <- list(median = stats::median(d), sd = stats::sd(d), n_cells = attr(d, "Size"))
  text <- c(sprintf("Hamming distance between cells: median %.3f, sd %.3f (%d cells)", distances$median, distances$sd,
                    distances$n_cells),
            sprintf("Unique sequences: %d of %d cells; %.1f cells share a sequence on average (at most %d)",
                    div$n_unique, div$n_cells, div$mean_shared, div$max_shared),
            sprintf("Entropy: %.2f bits per site; %.0f%% of the maximum for the sequences",
                    div$site_entropy, 100 * div$pattern_entropy))
  list(stats = list(distances = distances, diversity = div), text = text)
}

#' @rdname sim_summary
#' @export
summarize_expression <- function(expr, tree, gene_params) {
  stopifnot(methods::is(tree, "treedata"), is.data.frame(expr), is.data.frame(gene_params))
  tips <- tree@data$node[tree@data$status == 1]
  x <- as.matrix(expr[match(tips, expr$node), gene_params$gene])   # cells x genes, log scale
  sd_genes <- apply(x, 2, stats::sd)
  by_class <- tapply(sd_genes, gene_params$class_eff, mean)
  stats <- list(n_genes = nrow(gene_params), n_cells = nrow(x), class = table(gene_params$class),
                class_eff = table(gene_params$class_eff), mean = mean(x), sd = stats::sd(x),
                median_sd_gene = stats::median(sd_genes), mean_sd_by_class_eff = by_class)
  tab_text <- function(tab) paste(names(tab), tab, sep = " = ", collapse = ", ")
  text <- c(sprintf("Genes: %d   Cells: %d", stats$n_genes, stats$n_cells),
            sprintf("Simulated class (BM vs OU): %s", tab_text(stats$class)),
            sprintf("Effective class (OU1 / OUM by gap): %s", tab_text(stats$class_eff)),
            sprintf("Expression at the tips (log scale): mean %.2f, sd %.2f", stats$mean, stats$sd),
            sprintf("Median sd of a gene across cells: %.2f", stats$median_sd_gene),
            "Standard deviation across cells of the genes, by effective class:",
            paste0("  ", utils::capture.output(print(by_class))))
  .sim_summary(stats, text)
}

#' @rdname sim_summary
#' @export
summarize_counts <- function(counts, gene_params, size_factor = NULL, shift = NULL) {
  stopifnot(is.matrix(counts), is.data.frame(gene_params), nrow(counts) == nrow(gene_params))
  cell_total <- colSums(counts)
  gene_total <- rowSums(counts)
  size_obs <- cell_total / mean(cell_total)
  cor_size <- NULL
  if (!is.null(size_factor)) {
    if (!is.null(names(size_factor)) && all(colnames(counts) %in% names(size_factor))) size_factor <- size_factor[colnames(counts)]
    cor_size <- stats::cor(log(size_factor), log(size_obs))
  }
  cor_gene <- stats::cor(gene_params$log_g, log(gene_total + 1))
  by_class <- tapply(rowMeans(counts), gene_params$class_eff, mean)
  stats <- list(n_genes = nrow(counts), n_cells = ncol(counts), class = table(gene_params$class),
                class_eff = table(gene_params$class_eff), cor_cell_size = cor_size, cor_gene_level = cor_gene,
                fraction_zeros = mean(counts == 0), mean_count = mean(counts), max_count = max(counts), shift = shift,
                cell_total = summary(cell_total), mean_count_by_class_eff = by_class)
  tab_text <- function(tab) paste(names(tab), tab, sep = " = ", collapse = ", ")
  text <- c(sprintf("Genes: %d   Cells: %d", stats$n_genes, stats$n_cells),
            sprintf("Simulated class (BM vs OU): %s", tab_text(stats$class)),
            sprintf("Effective class (OU1 / OUM by gap): %s", tab_text(stats$class_eff)),
            if (!is.null(cor_size)) sprintf("Correlation of log true cell size and log realised cell size: %.3f", cor_size),
            sprintf("Correlation of log g and log total counts of the gene: %.3f", cor_gene),
            sprintf("Fraction of zeros: %.3f", stats$fraction_zeros),
            sprintf("Mean count per gene and cell: %.3f", stats$mean_count),
            sprintf("Maximum count: %s", format(stats$max_count, big.mark = ",")),
            if (!is.null(shift)) sprintf("Level shift applied (target mean count): %.3f", shift),
            "Total counts per cell:",
            paste0("  ", utils::capture.output(print(stats$cell_total))),
            "Mean count per gene, by effective class:",
            paste0("  ", utils::capture.output(print(by_class))))
  .sim_summary(stats, text)
}
