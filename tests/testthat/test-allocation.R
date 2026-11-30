strata <- data.frame(stratum = c("list", "area"), size = c(2000, 800), sd = c(12, 30), cost = c(40, 180))

test_that("allocation for a target variance reaches it at minimum cost", {
  a <- frame_allocation(strata, target_variance = 4e6)
  expect_s3_class(a, "fieldopt_allocation")
  expect_lte(attr(a, "variance"), 4e6)
  expect_equal(attr(a, "cost"), sum(a$n * strata$cost))
  # n_h proportional to N_h S_h / sqrt(c_h)
  ratio <- (2000 * 12 / sqrt(40)) / (800 * 30 / sqrt(180))
  expect_equal(a$n[1] / a$n[2], ratio, tolerance = 0.02)
  expect_message(print(a), "Minimum cost")
})

test_that("allocation for a budget stays within it", {
  b <- frame_allocation(strata, budget = 20000)
  expect_lte(attr(b, "cost"), 20000)
  expect_gt(attr(b, "cost"), 19600)
  expect_message(print(b), "Minimum variance")
  # the two problems are dual: the budget of the variance solution gives back its variance
  a <- frame_allocation(strata, target_variance = 4e6)
  b2 <- frame_allocation(strata, budget = attr(a, "cost"))
  expect_equal(attr(b2, "variance"), attr(a, "variance"), tolerance = 0.02)
})

test_that("bounds and inputs are validated", {
  expect_error(frame_allocation(strata), "exactly one")
  expect_error(frame_allocation(strata, target_variance = 1, budget = 1), "exactly one")
  expect_error(frame_allocation(strata[, c("size", "sd")], budget = 1), "cost")
  huge <- frame_allocation(strata, target_variance = 1e12)
  expect_true(all(huge$n == 2))
  expect_true(attr(huge, "bounded"))
  noname <- frame_allocation(strata[, -1], budget = 5000)
  expect_equal(noname$stratum, c("h1", "h2"))
})

test_that("domain targets add one constraint per variable and domain", {
  regions <- data.frame(
    stratum = c("n-high", "n-low", "s-high", "s-low"), region = c("north", "north", "south", "south"),
    size = c(200, 900, 400, 1500), cost = c(260, 170, 220, 140),
    sd_corn = c(40, 9, 30, 6), mean_corn = c(90, 12, 70, 10), sd_cattle = c(5, 12, 9, 14), mean_cattle = c(10, 25, 15, 30)
  )
  v_dom <- function(a, sd, d) {
    k <- regions$region == d
    sum(regions$size[k]^2 * regions[[sd]][k]^2 / a$n[k] - regions$size[k] * regions[[sd]][k]^2)
  }
  whole <- multivariate_allocation(regions, sd = "sd_corn", mean = "mean_corn", target_cv = 0.03)
  both <- multivariate_allocation(regions, sd = "sd_corn", mean = "mean_corn", target_cv = 0.03, domain = "region", domain_cv = 0.04)
  only <- multivariate_allocation(regions, sd = "sd_corn", mean = "mean_corn", domain = "region", domain_cv = 0.04)
  expect_null(attr(whole, "constraints"))
  expect_gte(attr(both, "cost"), attr(whole, "cost"))
  expect_equal(names(attr(both, "targets")), c("sd_corn", "sd_corn[north]", "sd_corn[south]"))
  cons <- attr(both, "constraints")
  expect_equal(cons$domain, c(NA, "north", "south"))
  totals <- tapply(regions$size * regions$mean_corn, regions$region, sum)
  expect_equal(cons$target[2:3], as.numeric((0.04 * totals[c("north", "south")])^2))
  expect_equal(cons$attained[2:3], c(v_dom(both, "sd_corn", "north"), v_dom(both, "sd_corn", "south")))
  expect_true(all(cons$attained <= cons$target * (1 + 1e-6)))
  expect_true(all(cons$cv[2:3] <= 0.04 + 1e-6))
  expect_lte(cons$cv[1], 0.03 + 1e-6)
  # here the domains bind and the whole follows from them
  expect_equal(cons$multiplier[1], 0)
  expect_true(all(cons$multiplier[2:3] > 0))
  expect_equal(only$n, both$n)
  expect_equal(glance(both)$domain, c(NA, "north", "south"))
  expect_message(print(both), "sd_corn\\[north\\]")
  # with independent domains the allocation is the one of each domain alone
  for (d in c("north", "south")) {
    one <- regions[regions$region == d, ]
    one$sd <- one$sd_corn
    alone <- frame_allocation(one, target_variance = (0.04 * sum(one$size * one$mean_corn))^2)
    expect_equal(only$n[regions$region == d], alone$n, tolerance = 1)
  }
  # two variables, a target per variable, by variance
  two <- multivariate_allocation(regions,
    sd = c("sd_corn", "sd_cattle"), mean = c("mean_corn", "mean_cattle"),
    domain = "region", domain_cv = c(0.05, 0.03)
  )
  expect_equal(nrow(attr(two, "constraints")), 4)
  expect_true(all(attr(two, "constraints")$cv <= rep(c(0.05, 0.03), 2) + 1e-6))
  byvar <- multivariate_allocation(regions, sd = "sd_corn", domain = "region", domain_variance = 2e6)
  expect_true(all(attr(byvar, "constraints")$attained <= 2e6 * (1 + 1e-6)))
  expect_error(multivariate_allocation(regions, sd = "sd_corn", domain = "region"), "needs a target")
  expect_error(multivariate_allocation(regions, sd = "sd_corn", domain_cv = 0.05, mean = "mean_corn"), "domain")
  expect_error(multivariate_allocation(regions, sd = "sd_corn", domain = "region", domain_cv = 0.05), "mean")
  expect_error(multivariate_allocation(regions, sd = "sd_corn", domain = "region", domain_cv = c(0.05, 0.1), mean = "mean_corn"), "one per variable")
  expect_error(multivariate_allocation(regions, sd = "sd_corn", domain = "region", domain_cv = 0.05, domain_variance = 1, mean = "mean_corn"), "only one")
})
