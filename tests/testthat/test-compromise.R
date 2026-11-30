compromise_strata <- function() {
  data.frame(
    stratum = c("high", "mid", "low"), size = c(300, 800, 2000), cost = c(250, 180, 150),
    sd_corn = c(40, 25, 3), sd_cattle = c(4, 10, 30)
  )
}
total_variance <- function(strata, sd, n) sum(strata$size^2 * strata[[sd]]^2 / n - strata$size * strata[[sd]]^2)

test_that("the minimax compromise equalises the losses within the budget", {
  st <- compromise_strata()
  vars <- c("sd_corn", "sd_cattle")
  a <- compromise_allocation(st, sd = vars, budget = 60000, totals = c(90000, 60000))
  expect_s3_class(a, "fieldopt_compromise_allocation")
  expect_lte(attr(a, "cost"), 60000)
  expect_equal(attr(a, "cost"), sum(a$cost * a$n))
  expect_true(all(a$n >= 2 & a$n <= a$size))
  for (v in vars) expect_equal(attr(a, "attained")[[v]], total_variance(st, v, a$n))
  expect_equal(attr(a, "loss"), attr(a, "attained") / attr(a, "optimum"))
  expect_true(all(attr(a, "loss") >= 1))
  expect_lt(abs(diff(attr(a, "loss"))), 0.03)
  expect_lt(attr(a, "gap"), 1e-8)
  expect_equal(attr(a, "cv"), sqrt(attr(a, "attained")) / c(sd_corn = 90000, sd_cattle = 60000))
  # the optimum of each variable alone is the cost-optimal allocation
  ind <- attr(a, "individual")
  expect_equal(dim(ind), c(3L, 2L))
  for (v in vars) {
    k <- st$size * st[[v]] / sqrt(st$cost)
    expect_equal(unname(ind[, v]), 60000 * k / sum(st$cost * k), tolerance = 1e-6)
    expect_equal(attr(a, "optimum")[[v]], total_variance(st, v, ind[, v]), tolerance = 1e-8)
    # and frame_allocation() with that variable cannot do better
    one <- st
    one$sd <- st[[v]]
    expect_gte(attr(frame_allocation(one, budget = 60000), "variance"), attr(a, "optimum")[[v]] * (1 - 1e-9))
  }
  # serving one variable alone costs the other much more than the compromise does
  corn_only <- round(ind[, "sd_corn"])
  expect_gt(total_variance(st, "sd_cattle", corn_only) / attr(a, "optimum")[["sd_cattle"]], 2 * max(attr(a, "loss")))
})

test_that("the three criteria are ordered as they should be", {
  st <- compromise_strata()
  vars <- c("sd_corn", "sd_cattle")
  mm <- compromise_allocation(st, vars, 60000)
  ws <- compromise_allocation(st, vars, 60000, criterion = "weighted")
  av <- compromise_allocation(st, vars, 60000, criterion = "average")
  worst <- function(a) max(attr(a, "loss"))
  expect_lte(worst(mm), worst(ws) + 1e-3)
  expect_lte(worst(mm), worst(av) + 1e-3)
  expect_lte(sum(attr(ws, "loss")), sum(attr(mm, "loss")) + 5e-3)
  expect_lte(sum(attr(ws, "loss")), sum(attr(av, "loss")) + 5e-3)
  expect_equal(unname(attr(ws, "weights")), c(0.5, 0.5))
  # weights pull the compromise towards a variable
  corn <- compromise_allocation(st, vars, 60000, criterion = "weighted", weights = c(9, 1))
  cattle <- compromise_allocation(st, vars, 60000, criterion = "weighted", weights = c(1, 9))
  expect_lt(attr(corn, "loss")[["sd_corn"]], attr(cattle, "loss")[["sd_corn"]])
  expect_lt(attr(cattle, "loss")[["sd_cattle"]], attr(corn, "loss")[["sd_cattle"]])
  expect_lt(attr(compromise_allocation(st, vars, 60000, criterion = "average", weights = c(1, 0)), "loss")[["sd_corn"]], 1.01)
  # one variable: every criterion is its own optimum
  for (crit in c("minimax", "weighted", "average")) {
    one <- compromise_allocation(st, "sd_corn", 60000, criterion = crit)
    expect_lt(attr(one, "loss")[["sd_corn"]], 1.01)
  }
})

test_that("a variable that is not binding gets a zero weight in the minimax", {
  st <- compromise_strata()
  st$sd_mix <- c(36, 26, 8)
  a <- compromise_allocation(st, c("sd_corn", "sd_cattle", "sd_mix"), 60000)
  expect_equal(attr(a, "weights")[["sd_mix"]], 0)
  expect_lt(attr(a, "loss")[["sd_mix"]], min(attr(a, "loss")[c("sd_corn", "sd_cattle")]))
  expect_message(print(a), "not binding")
})

test_that("tidy, glance and the checks of compromise_allocation", {
  st <- compromise_strata()
  vars <- c("sd_corn", "sd_cattle")
  a <- compromise_allocation(st, vars, 60000, totals = c(90000, 60000))
  td <- tidy(a)
  expect_equal(td$n, a$n)
  expect_true(all(c("n_alone_sd_corn", "n_alone_sd_cattle", "cost_total") %in% names(td)))
  gl <- glance(a)
  expect_equal(gl$variable, vars)
  expect_equal(gl$loss, unname(attr(a, "loss")))
  expect_equal(gl$criterion, rep("minimax", 2))
  expect_true("cv" %in% names(gl))
  expect_false("cv" %in% names(glance(compromise_allocation(st, vars, 60000))))
  no_names <- compromise_allocation(st[, -1], vars, 60000)
  expect_equal(no_names$stratum, c("h1", "h2", "h3"))
  expect_error(compromise_allocation(st, c("sd_corn", "nope"), 60000), "nope")
  expect_error(compromise_allocation(st, vars, -1), "budget")
  expect_error(compromise_allocation(st, vars, 1000), "two units per stratum")
  expect_error(compromise_allocation(st, vars, 60000, weights = c(1, 2)), "minimax")
  expect_error(compromise_allocation(st, vars, 60000, criterion = "weighted", weights = 1), "one number per variable")
  expect_error(compromise_allocation(st, vars, 60000, totals = 1), "totals")
  expect_error(compromise_allocation(st, vars, sum(st$size * st$cost)), "relative loss")
  # a budget near the census reaches the stratum sizes
  big <- compromise_allocation(st, vars, 0.9 * sum(st$size * st$cost))
  expect_true(attr(big, "bounded"))
  expect_true(all(big$n <= big$size))
})

test_that("the cost surface recovers stratum costs and a shared travel term", {
  set.seed(8)
  N <- cbind(near = sample(5:60, 25, TRUE), far = sample(5:60, 25, TRUE))
  g <- 100 + 20 * N[, "near"] + 45 * N[, "far"] + 30 * sqrt(rowSums(N))
  fit <- fit_cost_surface(N, g)
  expect_equal(unname(fit$coef), c(100, 20, 45, 30), tolerance = 1e-6)
  expect_equal(fit$r_squared, 1)
  expect_equal(surface_G(fit$coef, c(10, 20)), 100 + 200 + 900 + 30 * sqrt(30))
  expect_equal(unname(surface_marginal(fit$coef, c(10, 20))), c(20, 45) + 30 / (2 * sqrt(30)))
  # a term that would come out negative is dropped, and the marginal cost stays positive
  flat <- fit_cost_surface(N, 100 + 20 * N[, "near"] - 3 * N[, "far"])
  expect_equal(flat$coef[["a_far"]], 0)
  expect_true(all(flat$coef[-1] >= 0))
  expect_true(all(surface_marginal(flat$coef, c(10, 20)) > 0))
  grid <- surface_grid(c(10L, 20L), c(12L, 100L))
  expect_true(all(vapply(grid, function(v) all(v >= 2 & v <= c(12, 100)), logical(1))))
  expect_equal(anyDuplicated(vapply(grid, paste, character(1), collapse = "-")), 0)
})

test_that("compromise_design spends the budget at the routed cost", {
  cells <- expand.grid(x = 1:10, y = 1:10)
  cells$unit <- paste0("c", seq_len(nrow(cells)))
  cells$zone <- ifelse(cells$x <= 4, "near", "far")
  frame <- rbind(data.frame(unit = "depot", x = 1, y = 5, zone = NA), cells)
  model <- field_cost_model(per_travel = 4, per_unit = 30)
  planning <- data.frame(stratum = c("near", "far"), sd_corn = c(30, 12), sd_cattle = c(8, 20))
  a <- compromise_design(frame, "depot", model,
    strata = "zone", planning = planning, sd = c("sd_corn", "sd_cattle"),
    budget = 2500, method = "euclidean", n_rep = 2, iterations = 10
  )
  expect_s3_class(a, "fieldopt_compromise_allocation")
  expect_equal(a$size, c(40L, 60L))
  expect_lte(attr(a, "cost"), 2500)
  expect_gt(attr(a, "cost"), 0.93 * 2500)
  expect_true(attr(a, "converged"))
  expect_gt(attr(a, "r_squared"), 0.98)
  expect_equal(attr(a, "cost_average"), attr(a, "cost") / sum(a$n))
  expect_true(all(a$cost > 0))
  expect_message(print(a), "Routed cost")
  # the fitted cost is the cost of routing samples of that allocation
  m <- travel_matrix(frame, method = "euclidean")
  real <- vapply(1:6, function(k) {
    s <- select_units(frame[-1, ], n = stats::setNames(a$n, a$stratum), strata = "zone", coords = c("x", "y"), seed = 70 + k)
    route_fieldwork(m, s, "depot", cost_model = model, iterations = 20, certify = 0)$cost[["total"]]
  }, numeric(1))
  expect_lt(abs(mean(real) - attr(a, "cost")) / attr(a, "cost"), 0.03)
  # the guessed starting costs are far from the routed ones
  h <- attr(a, "history")
  expect_gt(max(h$marginal[[1]]), 1.2 * max(a$cost))
  expect_error(compromise_design(frame, "depot", model, strata = "nope", planning = planning, sd = "sd_corn", budget = 2500), "strata")
  expect_error(compromise_design(frame, "depot", model, strata = "zone", planning = planning[1, ], sd = "sd_corn", budget = 2500, method = "euclidean"), "one row for each stratum")
  expect_error(compromise_design(frame, "depot", model, strata = "zone", planning = planning, sd = "sd_corn", budget = 2500, method = "euclidean", cost_start = c(1, 2)), "named by stratum")
})
