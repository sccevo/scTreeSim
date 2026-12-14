test_that("site_gamma gives BEAST2 category rates with mean 1", {
  site <- site_gamma(shape = 0.5, ncat = 4)
  medians <- stats::qgamma(c(1, 3, 5, 7) / 8, shape = 0.5, rate = 0.5)

  expect_equal(site$rate, medians / mean(medians))
  expect_equal(site$prob, rep(0.25, 4))
})

test_that("invariant sites are an extra rate-0 class and the mean rate stays 1", {
  site <- site_gamma(shape = 0.5, ncat = 4, prop_invariant = 0.2)

  expect_equal(site$rate[1], 0)
  expect_equal(site$prob, c(0.2, rep(0.2, 4)))
  expect_equal(sum(site$rate * site$prob), 1)
})

test_that("site_gamma rejects invalid arguments", {
  expect_error(site_gamma(shape = 0), "shape")
  expect_error(site_gamma(shape = 1e-4), "too small")
  expect_error(site_gamma(shape = 1, ncat = 2.5), "ncat")
  expect_error(site_gamma(shape = 1, prop_invariant = 1), "prop_invariant")
})

test_that("get_site_classes puts every site in exactly one class", {
  withr::local_seed(1)
  site <- site_gamma(shape = 0.5, prop_invariant = 0.2)
  classes <- get_site_classes(site, n_sites = 50)

  expect_equal(sort(unlist(classes$sites)), 1:50)
  expect_true(all(classes$rate %in% site$rate))
  expect_length(classes$sites, length(classes$rate))
})
