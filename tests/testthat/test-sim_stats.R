# Statistics of the information content of the sequences, checked against established functions

stats_layers <- function() {
  tree <- make_tree3(30)
  set.seed(3)
  list(tree = tree,
       seq = sim_barcode_seq(tree, n_barcodes = 2, n_sites = 5, edit_rate = 0.8, edit_probs = c(0.5, 0.3, 0.2),
                             silencing_rate = 0.05),
       nonseq = sim_barcode_nonseq(tree, n_targets = 6, edit_rate = 1, edit_probs = c(0.5, 0.5)),
       generic = sim_barcode_generic(tree, n_barcodes = 1, n_sites = 5, edit_rate = 1, edit_probs = c(A = 0.5, B = 0.5)),
       bin = sim_binary(tree, n_sites = 12))
}

test_that("cell_distances is the Hamming distance between the pooled sequences of the cells", {
  l <- stats_layers()
  tips <- seq_len(ape::Ntip(l$tree@phylo))
  m <- do.call(cbind, lapply(l$seq[c("barcode_1", "barcode_2")], function(b) do.call(rbind, strsplit(b[tips], "_"))))
  d <- cell_distances(l$tree, l$seq)
  expect_s3_class(d, "dist")
  # Hamming distance = manhattan distance of the 0/1 indicators of every (site, state), halved, over the sites
  indicators <- do.call(cbind, lapply(seq_len(ncol(m)), function(j) outer(m[, j], unique(m[, j]), "==") * 1))
  expect_equal(as.vector(d), as.vector(stats::dist(indicators, "manhattan")) / 2 / ncol(m))
  expect_equal(attr(d, "Labels"), l$tree@phylo$tip.label)
  for (x in l[c("nonseq", "generic", "bin")]) expect_s3_class(cell_distances(l$tree, x), "dist")
})

test_that("cell_distances subsamples the cells reproducibly", {
  l <- stats_layers()
  d <- cell_distances(l$tree, l$seq, max_cells = 10, seed = 1)
  expect_equal(attr(d, "Size"), 10)
  expect_equal(d, cell_distances(l$tree, l$seq, max_cells = 10, seed = 1))
})

test_that("cell_diversity counts the unique sequences and their entropy", {
  tree <- small_barcode_tree()
  bc <- data.frame(node = 1:5, barcode_1 = c("0_1", "0_1", "2_1", "0_0", "0_0"))
  div <- cell_diversity(tree, bc)
  expect_equal(div$n_unique, 2)
  expect_equal(div$unique_frac, 2 / 3)
  expect_equal(c(div$mean_shared, div$max_shared), c(1.5, 2))
  expect_equal(div$site_entropy, mean(c(-(2 / 3 * log2(2 / 3) + 1 / 3 * log2(1 / 3)), 0)))
  l <- stats_layers()
  expect_equal(cell_diversity(l$tree, l$bin)$n_unique, nrow(unique(do.call(rbind, strsplit(l$bin$binary_1[1:30], "")))))
})

test_that("barcode_tally counts the edits of the cells", {
  l <- stats_layers()
  m <- do.call(cbind, lapply(l$seq[c("barcode_1", "barcode_2")], function(b) do.call(rbind, strsplit(b[1:30], "_"))))
  edited <- m != "0" & m != "4"
  outcomes <- barcode_tally(l$tree, l$seq, 4L)
  expect_equal(outcomes$n, as.vector(sort(table(m[edited]), decreasing = TRUE)))
  expect_equal(sum(outcomes$fraction), 1)
  cells <- barcode_tally(l$tree, l$seq, 4L, "cell")
  by_state <- split(cells, cells$state)
  expect_equal(vapply(by_state, function(x) sum(x$n_cells), 1), c(unedited = 30, edited = 30, missing = 30))
  expect_equal(sum(by_state$edited$n_sites * by_state$edited$n_cells), sum(edited))
  per_barcode <- barcode_tally(l$tree, l$seq, 4L, "barcode")
  expect_equal(as.vector(tapply(per_barcode$fraction, per_barcode$barcode, sum)), c(1, 1))
  expect_equal(sum(by_state$missing$n_sites * by_state$missing$n_cells), sum(m == "4"))
})

test_that("barcode_over_time gives the proportions of every node at its time", {
  l <- stats_layers()
  out <- barcode_over_time(l$tree, l$seq, 4L)
  phy <- l$tree@phylo
  expect_equal(out$node, seq_len(ape::Ntip(phy) + phy$Nnode))
  expect_equal(out$time, ape::node.depth.edgelength(phy) + ifelse(is.null(phy$root.edge), 0, phy$root.edge))
  expect_equal(out$unedited + out$edited + out$missing, rep(10, nrow(out)))
  expect_equal(sum(out$is_tip), ape::Ntip(phy))
  # edits accumulate: the root is the least edited node
  expect_lte(out$edited[out$node == ape::Ntip(phy) + 1], min(out$edited[out$is_tip]))
})

test_that("the summaries report the information content", {
  l <- stats_layers()
  s <- summarize_barcodes(l$tree, l$seq, 4L)
  expect_named(s$stats, c("n_cells", "barcodes", "saturation", "distances", "diversity", "branches", "events"))
  expect_match(format(s), "Hamming distance between cells: median")
  expect_match(format(summarize_binary(l$tree, l$bin)), "Unique sequences")
  expect_equal(s, summarize_barcodes(l$tree, l$seq, 4L))
})

test_that("barcode_events finds the edits on the branches and the summary counts the recurrent ones", {
  tree <- small_barcode_tree()
  bc <- data.frame(node = 1:5, barcode_1 = c("1_0", "1_2", "0_0", "0_0", "1_0"))
  ev <- barcode_events(tree, bc)
  expect_equal(ev[order(ev$node), ], tibble::tibble(node = c(2L, 5L), site = c(2L, 1L), outcome = c("2", "1")))
  s <- summarize_barcodes(tree, bc)
  expect_equal(s$stats$branches, list(internal = 1, with_edit = 1))
  expect_equal(s$stats$events$recurrent, 0)
  # the same outcome at the same site in two lineages is a recurrent edit
  bc$barcode_1[3] <- "1_0"
  expect_equal(summarize_barcodes(tree, bc)$stats$events$recurrent, 1 / 3)
})
