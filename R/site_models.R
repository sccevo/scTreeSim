# Site models describe rate variation across sites: a site in a class of rate r sees every branch
# distance (see clock_models.R) multiplied by r. A site model holds `rate` and `prob` (share of sites)
# per class; the mean rate over sites is 1.


#' Gamma site rate heterogeneity
#'
#' Discrete gamma rates across sites as in the BEAST2 `SiteModel`: `ncat` equally likely categories,
#' each with the median rate of its bin of a `Gamma(shape, rate = shape)` distribution, and
#' optionally a proportion of invariant sites (rate 0). Rates are scaled to mean 1 over all sites, so
#' the clock `rate` keeps its meaning.
#'
#' @param shape shape of the gamma distribution, positive; smaller values give more variation
#' @param ncat number of gamma categories
#' @param prop_invariant proportion of invariant sites, in `[0, 1)`
#'
#' @return an object of class `site_model`
#' @family site models
#' @export
site_gamma <- function(shape, ncat = 4, prop_invariant = 0) {
  .check_scalar(shape, strict = TRUE)
  .check_scalar(ncat, lower = 1)
  .check_scalar(prop_invariant)
  if (ncat != round(ncat)) stop("`ncat` must be a whole number.", call. = FALSE)
  if (prop_invariant >= 1) stop("`prop_invariant` must be < 1.", call. = FALSE)

  # median of each equal-probability bin
  rate <- stats::qgamma((2 * seq_len(ncat) - 1) / (2 * ncat), shape = shape, rate = shape)
  rate <- rate / mean(rate) / (1 - prop_invariant)
  if (anyNA(rate)) stop("`shape` is too small: all category rates underflow to 0.", call. = FALSE)
  prob <- rep((1 - prop_invariant) / ncat, ncat)
  if (prop_invariant > 0) {
    rate <- c(0, rate)
    prob <- c(prop_invariant, prob)
  }
  structure(list(rate = rate, prob = prob, shape = shape, ncat = ncat, prop_invariant = prop_invariant),
            class = "site_model")
}


#' Draw the rate class of every site
#'
#' Each site falls into a class of the site model independently. Use it to add rate heterogeneity to
#' another simulator: simulate the sites of each class on distances multiplied by the class rate.
#'
#' @param site a site model, see [site_gamma()]
#' @param n_sites number of sites
#'
#' @return a list with `rate`, the rate of each class that has sites, and `sites`, the indices of the
#'   sites in each of these classes
#' @family site models
#' @export
get_site_classes <- function(site, n_sites) {
  stopifnot(inherits(site, "site_model"))
  class_of_site <- sample.int(length(site$rate), n_sites, replace = TRUE, prob = site$prob)
  sites <- split(seq_len(n_sites), class_of_site)  # classes without sites are dropped
  list(rate = site$rate[as.integer(names(sites))], sites = unname(sites))
}


# Simulates the sites of each rate class separately: `run(sites, rate)` returns the sites x nodes raw
# matrix of these sites. Returns the matrix of all sites in their order, with the attribute `site_rates`.
.simulate_by_class <- function(site, n_sites, n_nodes, run) {
  classes <- get_site_classes(site, n_sites)
  states <- matrix(raw(1), n_sites, n_nodes)
  rates <- numeric(n_sites)
  for (k in seq_along(classes$rate)) {
    sites <- classes$sites[[k]]
    states[sites, ] <- run(sites, classes$rate[k])
    rates[sites] <- classes$rate[k]
  }
  structure(states, site_rates = rates)
}
