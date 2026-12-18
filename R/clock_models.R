# Clock models convert branch lengths (time) into evolutionary distances (expected substitutions
# per site). A clock holds
# - rate: substitutions per site per unit of time,
# - multipliers: function(branches) returning a mean-1 factor on the rate for each branch,
# - spike: see spike(), an optional extra distance per branch
# `branches` is the node table of the tree, one row per node for the branch ending in it (the root's
# row is the root edge), with columns `node`, `parent`, `length` (time) and the node data (e.g. `type`).
# Distance of a branch = multiplier * rate * length (+ spike).

.clock_model <- function(rate, multipliers, spike = NULL, ...) {
  if (!is.null(spike) && !inherits(spike, "clock_spike")) {
    stop("`spike` must be NULL or created by spike().", call. = FALSE)
  }
  structure(list(rate = rate, multipliers = multipliers, spike = spike, ...), class = "clock_model")
}


.check_scalar <- function(x, lower = 0, strict = FALSE) {
  name <- deparse(substitute(x))
  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) && (if (strict) x > lower else x >= lower)
  if (!ok) {
    stop("`", name, "` must be a finite number ", if (strict) ">" else ">=", " ", lower, ".", call. = FALSE)
  }
}


#' Strict clock
#'
#' All branches evolve at the same `rate`, so the evolutionary distance of a branch is
#' `rate * branch length`, with branch lengths in time.
#'
#' @param rate substitutions per site per unit of time, non-negative
#' @param spike optional division-triggered spikes, see [spike()]
#'
#' @return an object of class `clock_model`, see [clock_tree()]
#' @family clock models
#' @export
clock_strict <- function(rate = 1, spike = NULL) {
  .check_scalar(rate)
  .clock_model(rate, function(branches) rep(1, nrow(branches)), spike = spike)
}


#' Uncorrelated relaxed clock
#'
#' Every branch, including the root edge, evolves at `multiplier * rate`, with multipliers drawn
#' independently per branch from a distribution with mean 1. Each call of [clock_tree()] is a new draw.
#'
#' * `"lognormal"`: `exp(sd * z - sd^2 / 2)` with `z ~ N(0, 1)`, the BEAST2 uncorrelated lognormal clock
#'   (`LogNormalDistributionModel` with `M = 1`, `S = sd`, `meanInRealSpace = true`), drawn
#'   continuously and not normalised. `sd = 0` is the strict clock.
#' * `"gamma"`: `Gamma(shape, rate = shape)`, coefficient of variation `1 / sqrt(shape)`.
#' * `"exponential"`: `Exp(1)`, the gamma with `shape = 1`.
#'
#' @param rate mean substitutions per site per unit of time, non-negative
#' @param dist distribution of the multipliers
#' @param sd standard deviation of the log multiplier, non-negative (`"lognormal"` only)
#' @param shape shape of the multiplier, positive (`"gamma"` only)
#' @inheritParams clock_strict
#'
#' @return an object of class `clock_model`, see [clock_tree()]
#' @family clock models
#' @export
clock_relaxed <- function(rate = 1, dist = c("lognormal", "gamma", "exponential"), sd = NULL, shape = NULL,
                          spike = NULL) {
  .check_scalar(rate)
  dist <- match.arg(dist)
  draw <- .multiplier_draw(dist, sd, shape)
  .clock_model(rate, function(branches) draw(nrow(branches)), spike = spike, dist = dist, sd = sd, shape = shape)
}

# function(n) drawing n mean-1 multipliers; each distribution takes its own parameter and no other
.multiplier_draw <- function(dist, sd, shape) {
  needed <- switch(dist, lognormal = "sd", gamma = "shape", exponential = character(0))
  given <- c("sd", "shape")[c(!is.null(sd), !is.null(shape))]
  if (!setequal(given, needed)) {
    stop("The ", dist, " clock takes ",
         switch(dist, lognormal = "`sd` only", gamma = "`shape` only", exponential = "neither `sd` nor `shape`"),
         ".", call. = FALSE)
  }

  switch(dist,
    lognormal = {
      .check_scalar(sd)
      function(n) exp(sd * stats::rnorm(n) - sd^2 / 2)
    },
    gamma = {
      .check_scalar(shape, strict = TRUE)
      function(n) stats::rgamma(n, shape = shape, rate = shape)
    },
    exponential = function(n) stats::rexp(n)
  )
}


#' Correlated relaxed clock
#'
#' Related branches evolve at similar rates: each branch starts from the multiplier of its parent's
#' branch and takes a lognormal step with variance `sd^2 * length`, where `length` is its own length
#' in time (autocorrelated lognormal clock, Ho et al. 2005):
#' `log m ~ N(log m_parent - sd^2 * length / 2, sd^2 * length)`.
#' The evolutionary distance of the branch is `m * rate * length`. Each call of [clock_tree()] is a
#' new draw.
#'
#' The origin has multiplier 1, so the root edge takes the first step and the whole tree inherits it;
#' without a root edge the root's children start from 1. Every branch has a mean multiplier of 1 over
#' draws, but branches change together, so the mean over the tree of one draw can be well above or
#' below 1 (it is not normalised).
#'
#' The variance of the log multiplier is `sd^2 * t`, with `t` the time from the origin, so `sd`
#' depends on the time units of the tree. On tall trees most lineages slow down while a few become
#' very fast. `sd = 0` is the strict clock.
#'
#' On collapsed trees (`collapse = TRUE`) a merged branch takes one multiplier instead of one per
#' segment, so its distance varies more.
#'
#' @param rate substitutions per site per unit of time at the origin and on average on each branch,
#'   non-negative
#' @param sd standard deviation of the change of the log multiplier per square root of a time unit,
#'   non-negative
#' @inheritParams clock_strict
#'
#' @return an object of class `clock_model`, see [clock_tree()]
#' @family clock models
#' @export
clock_correlated <- function(rate = 1, sd, spike = NULL) {
  .check_scalar(rate)
  .check_scalar(sd)
  multipliers <- function(branches) {
    n <- nrow(branches)
    step <- exp(sd * sqrt(branches$length) * stats::rnorm(n) - sd^2 * branches$length / 2)
    .inherit_down(branches, rep(TRUE, n), step, multiply = TRUE)
  }
  .clock_model(rate, multipliers, spike = spike, sd = sd)
}


#' Random local clock
#'
#' Rate shifts happen at random branches and are inherited by all descendants until the next
#' shift (BEAST2 `RandomLocalClockModel`). Each branch except the root edge shifts with probability
#' `prob`; the shift factor has mean 1 and is drawn as in [clock_relaxed()]. The root edge keeps
#' the base `rate`. Multipliers have mean 1 and are not normalised. `prob = 0` is the strict clock.
#'
#' @param prob probability that a branch shifts the rate, in 0 to 1
#' @param multiply `FALSE`: a shift replaces the inherited multiplier (BEAST2 default); `TRUE`: it
#'   multiplies it
#' @inheritParams clock_relaxed
#'
#' @return an object of class `clock_model`, see [clock_tree()]
#' @family clock models
#' @export
clock_random_local <- function(rate = 1, prob, dist = c("lognormal", "gamma", "exponential"), sd = NULL,
                               shape = NULL, multiply = FALSE, spike = NULL) {
  .check_scalar(rate)
  if (!(is.numeric(prob) && length(prob) == 1 && isTRUE(prob >= 0 && prob <= 1))) {
    stop("`prob` must be a probability between 0 and 1.", call. = FALSE)
  }
  dist <- match.arg(dist)
  draw <- .multiplier_draw(dist, sd, shape)

  multipliers <- function(branches) {
    shifted <- stats::runif(nrow(branches)) < prob
    shifted[branches$parent == branches$node] <- FALSE  # the root edge never shifts
    .inherit_down(branches, shifted, draw(nrow(branches)), multiply)
  }
  .clock_model(rate, multipliers, spike = spike, dist = dist, sd = sd, shape = shape, prob = prob, multiply = multiply)
}

# Multiplier of each branch: 1 at the root edge unless it shifted; a branch that `shifted` takes `value` (times the
# inherited multiplier if `multiply`), any other branch the multiplier of its parent's branch. Settles one
# level of the tree per round.
.inherit_down <- function(branches, shifted, value, multiply = FALSE) {
  parent_row <- match(branches$parent, branches$node)
  is_root <- parent_row == seq_along(parent_row)
  m <- rep(1, nrow(branches))
  repeat {
    inherited <- m[parent_row]
    new_m <- ifelse(shifted, if (multiply) inherited * value else value, inherited)
    new_m[is_root] <- ifelse(shifted[is_root], value[is_root], 1)
    if (identical(new_m, m)) return(m)
    m <- new_m
  }
}


#' Local clock
#'
#' Clades evolve at their own relative rate, inherited by all descendants (BEAST1 local clock,
#' flexible local clock). A clade is a node (its MRCA) and everything below it. Where clades are
#' nested the innermost one applies. The multipliers are fixed relative rates, not mean 1: `rate`
#' is the rate outside the clades.
#'
#' @param clades relative rates of the clades (non-negative), named by the node id of the
#'   clade's MRCA, an internal node, e.g. `c("12" = 3)` (see `ape::getMRCA()`). Node ids belong
#'   to one tree.
#' @param stem `FALSE`: the clade's rate starts at the children of the MRCA; `TRUE`: the branch
#'   ending in the MRCA (the root edge for the root) is included.
#' @inheritParams clock_strict
#'
#' @return an object of class `clock_model`, see [clock_tree()]
#' @family clock models
#' @export
clock_local <- function(rate = 1, clades, stem = FALSE, spike = NULL) {
  .check_scalar(rate)
  ids <- suppressWarnings(as.integer(names(clades)))
  if (!(is.numeric(clades) && length(clades) >= 1 && isTRUE(all(clades >= 0)) && length(ids) == length(clades))) {
    stop("`clades` must be non-negative numbers named by node ids.", call. = FALSE)
  }

  multipliers <- function(branches) {
    parent_row <- match(branches$parent, branches$node)
    is_root <- parent_row == seq_along(parent_row)
    if (!all(ids %in% branches$parent[!is_root])) {
      stop("`clades` must be named by internal nodes of the tree.", call. = FALSE)
    }

    # outer clades first, so that inner ones overwrite them
    n_ancestors <- vapply(ids, function(id) {
      i <- match(id, branches$node); n <- 0
      while (!is_root[i]) { i <- parent_row[i]; n <- n + 1 }
      n
    }, numeric(1))
    shifted <- rep(FALSE, nrow(branches))
    value <- rep(1, nrow(branches))
    for (k in order(n_ancestors)) {
      rows <- if (stem) match(ids[k], branches$node) else which(branches$parent == ids[k] & !is_root)
      shifted[rows] <- TRUE
      value[rows] <- clades[[k]]
    }
    .inherit_down(branches, shifted, value)
  }
  .clock_model(rate, multipliers, spike = spike, clades = clades, stem = stem)
}


#' Division-triggered spikes
#'
#' A spike is a burst of evolution at a cell division. Each branch whose parent node divided
#' (`status == 2`, or any internal node without a `status` column) gets an independent spike,
#' added to its distance and not scaled by the clock. The root edge gets none.
#'
#' * `shape = Inf` (default): fixed spike `mean` per division. Across `l` sites this gives about
#'   `Poisson(l * mean)` substitutions per daughter branch, as for a genome-wide count of
#'   `mu = l * mean` new mutations per offspring (Dieselhorst & Berg).
#' * finite `shape`: `mean * Gamma(shape, rate = shape)` per division, coefficient of variation
#'   `1 / sqrt(shape)` (MultiTypeSpikeModel, Ciuffi et al.), so substitution counts are
#'   over-dispersed (variance `mu + mu^2 / shape`).
#'
#' Collapsed trees hide divisions on their branches. An optional `hidden_divisions` column of the
#' tree data (counts per node, for the branch ending in it) adds that many spikes to a branch,
#' including the root edge if the tree has one. Leave it out on trees with single-child nodes (`collapse = FALSE`),
#' which show these divisions as nodes.
#'
#' @param mean spike per division and daughter branch in expected substitutions per site,
#'   non-negative
#' @param shape shape of the gamma-distributed spike, positive; `Inf` for a fixed spike
#' @param by_type optional non-negative multipliers of `mean` per type of the dividing (parent)
#'   node, indexed by type + 1 (requires a `type` column); `0` = no spikes for that type, `NA`
#'   only for types that never divide
#'
#' @return an object of class `clock_spike`, for the `spike` argument of the clock models
#' @family clock models
#' @export
spike <- function(mean, shape = Inf, by_type = NULL) {
  .check_scalar(mean)
  if (!(is.numeric(shape) && length(shape) == 1 && !is.na(shape) && shape > 0)) {
    stop("`shape` must be a positive number or Inf.", call. = FALSE)
  }
  if (!is.null(by_type) && !(is.numeric(by_type) && length(by_type) >= 1 && all(by_type >= 0, na.rm = TRUE) &&
                             !all(is.na(by_type)))) {
    stop("`by_type` must be NULL or a vector of non-negative numbers (NA for unused types).", call. = FALSE)
  }

  distances <- function(branches) {
    n_events <- .division_counts(branches)
    parent_row <- match(branches$parent, branches$node)
    size <- mean * .spike_type_multipliers(by_type, branches, parent_row, n_events > 0)
    if (is.infinite(shape)) size * n_events else size * stats::rgamma(nrow(branches), n_events * shape, shape)
  }
  structure(list(mean = mean, shape = shape, by_type = by_type, distances = distances), class = "clock_spike")
}

# Number of divisions on each branch: 1 if its parent node divided (0 for the root edge), plus the
# divisions hidden on the branch (optional `hidden_divisions` column). Sums of N gamma spikes are
# Gamma(N * shape, shape), so the draw in spike() needs no change.
.division_counts <- function(branches) {
  is_root <- branches$parent == branches$node
  divided <- if ("status" %in% names(branches)) {
    branches$node[branches$status %in% 2]
  } else {
    unique(branches$parent[!is_root])  # every internal node
  }
  explicit <- as.numeric(!is_root & branches$parent %in% divided)
  if (is.null(branches$hidden_divisions)) explicit else explicit + branches$hidden_divisions
}

# by_type multiplier of each branch from the type of its parent (1 without by_type, 0 if not spiked);
# NA for missing or unknown types, caught by the check in clock_tree()
.spike_type_multipliers <- function(by_type, branches, parent_row, spiked) {
  if (is.null(by_type)) return(rep(1, nrow(branches)))
  if (is.null(branches$type)) return(rep(NA_real_, nrow(branches)))
  mult <- by_type[match(branches$type[parent_row], seq_along(by_type) - 1)]
  mult[!spiked] <- 0
  mult
}


#' Evolutionary distances on a tree
#'
#' `clock_tree()` draws the evolutionary distance (expected substitutions per site) of every branch
#' under a clock model and stores it in a `distance` column of the tree data, one value per node for
#' the branch ending in it (the root's value belongs to the root edge). Branch lengths stay in time
#' units. Spikes of the clock (see [spike()]) are included. Random clocks and spikes give a new draw on every call, so storing the distances lets several
#' simulations share one draw.
#'
#' `distance_tree()` returns the tree with the distances as branch lengths.
#'
#' @param tree a treedata object
#' @param clock a clock model, e.g. [clock_strict()]
#'
#' @return a treedata object
#' @family clock models
#' @export
clock_tree <- function(tree, clock = clock_strict()) {
  stopifnot(methods::is(tree, "treedata"), inherits(clock, "clock_model"))
  draw <- .clock_draw(tree, clock)
  d <- draw$rate * draw$length + draw$spike

  # the column is per node, so it goes stale if branches are merged later (collapsing, pruning)
  if (nrow(tree@data) == 0) tree@data <- tibble::tibble(node = seq_along(d))
  tree@data$distance <- d[tree@data$node]
  tree
}


# One draw of a clock on a tree, per node (for the branch ending in it, the root's value belongs to
# the root edge): `rate` = multiplier x clock rate (distance per unit of time), `length` (time) and `spike`
# (extra distance, not scaled by the clock), so that the distance of a branch is rate * length + spike.
# Used by clock_tree() and the barcode simulators.
.clock_draw <- function(tree, clock) {
  stopifnot(methods::is(tree, "treedata"), inherits(clock, "clock_model"))
  branches <- as.data.frame(tibble::as_tibble(tree))
  has_root_edge <- !is.null(tree@phylo$root.edge)
  root_edge <- if (has_root_edge) tree@phylo$root.edge else 0
  branches$length <- ifelse(branches$parent == branches$node, root_edge, branches$branch.length)

  n <- nrow(branches)
  rate <- length <- spike <- numeric(n)
  rate[branches$node] <- clock$multipliers(branches) * clock$rate
  length[branches$node] <- branches$length
  if (!is.null(clock$spike)) spike[branches$node] <- clock$spike$distances(branches)
  # no root edge, no evolution on it (hidden divisions on the root row are dropped)
  if (!has_root_edge) spike[ape::Ntip(tree@phylo) + 1L] <- 0
  if (anyNA(rate) || anyNA(spike) || any(rate * length + spike < 0)) {
    stop("The clock gave missing or negative distances; check the tree's `type` and ",
         "`hidden_divisions` against the spike's `by_type`.", call. = FALSE)
  }
  list(rate = rate, length = length, spike = spike)
}


#' @rdname clock_tree
#' @export
distance_tree <- function(tree) {
  d <- .node_distances(tree)
  # each edge takes the distance of its child node
  phy <- tree@phylo
  phy$edge.length <- d[phy$edge[, 2]]
  if (!is.null(phy$root.edge)) phy$root.edge <- d[ape::Ntip(phy) + 1]
  tree@phylo <- phy
  tree
}


# the `distance` column as a vector indexed by node id
.node_distances <- function(tree) {
  stopifnot(methods::is(tree, "treedata"))
  d <- rep(NA_real_, ape::Ntip(tree@phylo) + tree@phylo$Nnode)
  if ("distance" %in% names(tree@data)) d[tree@data$node] <- tree@data$distance
  if (anyNA(d)) stop("`tree` needs a `distance` for every node; see clock_tree().", call. = FALSE)
  d
}
