# Compromise allocation ---------------------------------------------------------

#' Compromise allocation for several study variables within a budget
#'
#' With one budget and several study variables, each variable has its own
#' optimum allocation (`n_h` proportional to `N_h S_h / sqrt(c_h)`, Cochran
#' 1977, Section 5.5) and the optima disagree: the allocation that is best
#' for a concentrated variable starves the strata where a spread variable
#' lives. This function finds an allocation that gives up a little on each,
#' and reports what each variable gives up as its **relative loss**: the
#' variance of its estimated total under the compromise divided by its
#' variance under its own optimum for the same budget (1.3 reads "30 percent
#' more variance than this variable could have had").
#'
#' Three criteria are offered. `"minimax"` minimises the largest loss, so no
#' variable is sacrificed; the variables whose loss is below the maximum get
#' a zero weight in the result. `"weighted"` minimises the weighted sum of
#' the losses (Chatterjee 1967; Cochran 1977, Section 5A.4), and trades a
#' larger loss on some variables for a smaller total. `"average"` averages
#' the optimum allocations of the variables (Cochran 1977, Section 5A.3).
#' Every stratum keeps at least two units and at most its size, and the
#' sizes are rounded so that the cost stays within the budget.
#'
#' [multivariate_allocation()] answers the other question: the minimum cost
#' that meets a variance target for every variable. Use it when the targets
#' are given and the budget is open; use this one when the budget is given.
#'
#' @param strata Data frame with columns `size`, `cost`, optionally `stratum`,
#'   and one standard-deviation column per study variable. The `cost` of a
#'   unit can come from the routing ([routed_unit_cost()] by stratum).
#' @param sd Names of the standard-deviation columns, one per variable.
#' @param budget Total cost allowed (`sum cost * n`); with `cost = 1` it is
#'   the total sample size.
#' @param criterion `"minimax"`, `"weighted"` or `"average"`.
#' @param weights Weights of the variables for `"weighted"` and `"average"`,
#'   in the order of `sd` (equal by default).
#' @param totals Optional population totals of the variables, to report the
#'   coefficients of variation.
#' @return The strata with a column `n`, of class
#'   `fieldopt_compromise_allocation`, with attributes `cost`, `budget`,
#'   `criterion`, `attained` (variance of each total), `optimum` (its
#'   variance under the variable's own optimum allocation), `loss`
#'   (`attained / optimum`), `weights` (those given, or the multipliers of
#'   the minimax solution), `individual` (a matrix with the optimum
#'   allocation of each variable alone), `cv` (when `totals` are given),
#'   `gap` (relative duality gap of the minimax solution before rounding)
#'   and `bounded`. `tidy()` gives the strata with the allocation each
#'   variable would have had; `glance()` one row per variable.
#' @references Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed.,
#'   Sections 5A.3-5A.4. Wiley. Chatterjee, S. (1967). A note on optimum
#'   allocation. *Scandinavian Actuarial Journal*, 1967, 40-44.
#'   \doi{10.1080/03461238.1967.10406206}. Yates, F.
#'   (1960). *Sampling Methods for Censuses and Surveys*, 3rd ed. Griffin.
#' @export
#' @examples
#' strata <- data.frame(
#'   stratum = c("high", "mid", "low"), size = c(300, 800, 2000),
#'   cost = c(250, 180, 150), sd_corn = c(40, 25, 3), sd_cattle = c(4, 10, 30)
#' )
#' a <- compromise_allocation(strata, sd = c("sd_corn", "sd_cattle"), budget = 60000)
#' a
#' glance(compromise_allocation(strata,
#'   sd = c("sd_corn", "sd_cattle"), budget = 60000,
#'   criterion = "weighted", weights = c(3, 1)
#' ))
compromise_allocation <- function(strata, sd, budget, criterion = c("minimax", "weighted", "average"),
                                  weights = NULL, totals = NULL) {
  criterion <- rlang::arg_match(criterion)
  strata <- tibble::as_tibble(strata)
  for (col in c("size", "cost", sd)) if (!col %in% names(strata)) cli::cli_abort("{.arg strata} needs a column {.field {col}}.")
  if (!is.numeric(budget) || length(budget) != 1L || is.na(budget) || budget <= 0) cli::cli_abort("{.arg budget} must be a single positive number.")
  if (!is.null(weights)) {
    if (criterion == "minimax") cli::cli_abort("{.arg weights} are not used by the {.val minimax} criterion: it finds the weights itself.")
    if (!is.numeric(weights) || length(weights) != length(sd)) cli::cli_abort("{.arg weights} needs one number per variable in {.arg sd}.")
  }
  if (!is.null(totals) && (!is.numeric(totals) || length(totals) != length(sd))) cli::cli_abort("{.arg totals} needs one number per variable in {.arg sd}.")
  S <- as.matrix(strata[, sd])
  storage.mode(S) <- "double"
  res <- allocate_compromise_rs(
    as.integer(strata$size), as.numeric(strata$cost), as.numeric(t(S)), as.numeric(budget),
    if (is.null(weights)) numeric() else as.numeric(weights), criterion
  )
  strata$n <- res$n
  if (!"stratum" %in% names(strata)) strata$stratum <- paste0("h", seq_len(nrow(strata)))
  named <- function(v) stats::setNames(as.numeric(v), sd)
  individual <- matrix(res$individual, nrow(strata), length(sd), byrow = TRUE, dimnames = list(strata$stratum, sd))
  structure(strata,
    class = c("fieldopt_compromise_allocation", class(strata)), cost = res$cost, budget = budget, criterion = criterion,
    variables = sd, attained = named(res$attained), optimum = named(res$optimum), loss = named(res$loss),
    weights = named(res$weights), individual = individual,
    cv = if (is.null(totals)) NULL else named(sqrt(res$attained) / abs(totals)),
    gap = res$gap, bounded = res$bounded
  )
}

#' @export
print.fieldopt_compromise_allocation <- function(x, ...) {
  loss <- attr(x, "loss")
  w <- attr(x, "weights")
  cv <- attr(x, "cv")
  minimax <- attr(x, "criterion") == "minimax"
  cli::cli_h1("Compromise allocation ({attr(x, 'criterion')})")
  cli::cli_text(
    "n = {sum(x$n)} for a cost of {signif(attr(x, 'cost'), 4)} (budget {signif(attr(x, 'budget'), 4)}); ",
    "largest loss {signif(100 * (max(loss) - 1), 3)}% above a variable's own optimum",
    "{if (attr(x, 'bounded')) '; a bound on n_h was active' else ''}."
  )
  if (!is.null(attr(x, "cost_coef"))) {
    cli::cli_text(
      "Routed cost: the column {.field cost} is the marginal cost per unit of each stratum; average {signif(attr(x, 'cost_average'), 4)} per unit ",
      "(surface fitted on {nrow(attr(x, 'cost_points'))} routed allocations, R-squared {signif(attr(x, 'r_squared'), 3)}",
      "{if (attr(x, 'converged')) '' else '; not converged'})."
    )
  }
  for (v in names(loss)) {
    cli::cli_text(
      "{v}: variance {signif(attr(x, 'attained')[[v]], 4)}, {signif(loss[[v]], 4)} times its optimum {signif(attr(x, 'optimum')[[v]], 4)}",
      "{if (!is.null(cv)) paste0(' (CV ', signif(100 * cv[[v]], 3), '%)') else ''}",
      "{if (minimax && w[[v]] == 0) ' (not binding)' else ''}."
    )
  }
  print(tibble::as_tibble(unclass(x))[, c("stratum", "size", "cost", "n")])
  invisible(x)
}

#' @rdname compromise_allocation
#' @param x A `fieldopt_compromise_allocation`.
#' @param ... Unused.
#' @method tidy fieldopt_compromise_allocation
#' @export
tidy.fieldopt_compromise_allocation <- function(x, ...) {
  d <- tibble::as_tibble(unclass(x))
  out <- d[, c("stratum", "size", "cost", "n")]
  out$cost_total <- out$cost * out$n
  ind <- attr(x, "individual")
  for (v in colnames(ind)) out[[paste0("n_alone_", v)]] <- ind[, v]
  out
}

#' @rdname compromise_allocation
#' @method glance fieldopt_compromise_allocation
#' @export
glance.fieldopt_compromise_allocation <- function(x, ...) {
  out <- tibble::tibble(
    variable = attr(x, "variables"), optimum = as.numeric(attr(x, "optimum")), attained = as.numeric(attr(x, "attained")),
    loss = as.numeric(attr(x, "loss")), weight = as.numeric(attr(x, "weights"))
  )
  if (!is.null(attr(x, "cv"))) out$cv <- as.numeric(attr(x, "cv"))
  out$n <- sum(x$n)
  out$cost <- attr(x, "cost")
  out$criterion <- attr(x, "criterion")
  out
}

# Compromise allocation with the routed field cost ------------------------------

#' Compromise allocation with the stratum costs taken from the routing
#'
#' [compromise_allocation()] needs the cost of a unit in each stratum, which
#' is not a constant: the units of all strata share the routes, and a
#' stratum far from the depot or thinly spread costs more to reach. This
#' function measures the field cost by routing samples of several
#' allocations around the current one, fits the cost surface
#' `G(n) = c0 + sum_h a_h n_h + b sqrt(sum_h n_h)` (a cost per unit of each
#' stratum plus a travel term shared by the whole sample, as in
#' [routed_cost_curve()]), and allocates again with the **marginal** costs
#' `a_h + b / (2 sqrt(n))`, as [two_stage_design()] does. The sample sizes
#' come from the fitted surface, so the design spends the budget at its
#' routed cost. It stops when the allocation no longer changes.
#'
#' The relative losses are those of [compromise_allocation()] at the final
#' marginal costs: each variable's own optimum is priced with the same
#' costs as the compromise.
#'
#' @inheritParams cost_variance_frontier
#' @inheritParams compromise_allocation
#' @param strata Column of `frame` with the stratum of each unit.
#' @param planning Data frame with a column `stratum` (the strata of
#'   `frame`) and one standard-deviation column per study variable.
#' @param budget Field budget, in the currency of the cost model.
#' @param cost_start Starting cost per unit of each stratum, named by
#'   stratum (default: the visit and interview costs plus the travel cost of
#'   the median trip from the depot to the units of the stratum).
#' @param max_iter Maximum number of rounds.
#' @param n_rep Routed samples per allocation of the cost surface.
#' @return The final `fieldopt_compromise_allocation`, whose column `cost` is
#'   the marginal cost per unit of each stratum and whose attribute `cost`
#'   is the routed cost `G(n)`, with the extra attributes `cost_average`
#'   (`G(n) / n`), `cost_coef` (`c0`, one `a` per stratum, `b`),
#'   `cost_points` (the routed allocations with their mean cost),
#'   `r_squared` of the surface, `history` (one row per round) and
#'   `converged`.
#' @export
#' @examples
#' set.seed(4)
#' cells <- expand.grid(x = 1:12, y = 1:12)
#' cells$unit <- paste0("c", seq_len(nrow(cells)))
#' cells$zone <- ifelse(cells$x <= 4, "near", "far")
#' frame <- rbind(data.frame(unit = "depot", x = 1, y = 6, zone = NA), cells)
#' model <- field_cost_model(per_travel = 4, per_unit = 30)
#' planning <- data.frame(
#'   stratum = c("near", "far"), sd_corn = c(30, 12), sd_cattle = c(8, 20)
#' )
#' compromise_design(frame, "depot", model,
#'   strata = "zone", planning = planning, sd = c("sd_corn", "sd_cattle"),
#'   budget = 3000, method = "euclidean", n_rep = 2, iterations = 10
#' )
compromise_design <- function(frame, depot, cost_model, strata, planning, sd, budget,
                              criterion = c("minimax", "weighted", "average"), weights = NULL, totals = NULL,
                              cost_start = NULL, max_iter = 6, size = NULL, selection = c("lpm", "systematic", "srs"),
                              matrix = NULL, method = c("haversine", "euclidean", "osrm"), max_length = Inf,
                              max_stops = Inf, n_rep = 5, iterations = 100, seed = 1) {
  criterion <- rlang::arg_match(criterion)
  selection <- rlang::arg_match(selection)
  method <- rlang::arg_match(method)
  if (!inherits(cost_model, "field_cost_model")) cli::cli_abort("{.arg cost_model} must come from {.fn field_cost_model}.")
  frame <- tibble::as_tibble(frame)
  if (!"unit" %in% names(frame) || !depot %in% frame$unit) cli::cli_abort("{.arg frame} needs a column {.field unit} that contains {.val {depot}}.")
  if (!is.character(strata) || length(strata) != 1L || !strata %in% names(frame)) cli::cli_abort("{.arg strata} must be the name of a column of {.arg frame}.")
  planning <- tibble::as_tibble(planning)
  for (col in c("stratum", sd)) if (!col %in% names(planning)) cli::cli_abort("{.arg planning} needs a column {.field {col}}.")
  units <- frame[frame$unit != depot, ]
  h <- as.character(units[[strata]])
  if (anyNA(h)) cli::cli_abort("Every unit of {.arg frame} other than the depot needs a stratum.")
  planning$stratum <- as.character(planning$stratum)
  if (anyDuplicated(planning$stratum) || !setequal(planning$stratum, unique(h))) {
    cli::cli_abort("{.arg planning} needs exactly one row for each stratum of {.arg frame}: {.val {sort(unique(h))}}.")
  }
  names_h <- planning$stratum
  big_n <- as.integer(table(h)[names_h])
  if (is.null(matrix)) matrix <- travel_matrix(frame, method = method)
  if (is.null(cost_start)) {
    m <- unclass(matrix)
    ipu <- if (is.function(cost_model$interviews_per_unit)) 1 else mean(cost_model$interviews_per_unit)
    cost_start <- vapply(names_h, function(s) {
      cost_model$per_unit + cost_model$per_interview * ipu + cost_model$per_travel * stats::median(m[depot, units$unit[h == s]])
    }, numeric(1))
  } else if (is.null(names(cost_start)) || !all(names_h %in% names(cost_start))) {
    cli::cli_abort("{.arg cost_start} must be named by stratum.")
  }
  table_h <- planning[, c("stratum", sd)]
  table_h$size <- big_n
  allocate <- function(costs, b) {
    table_h$cost <- as.numeric(costs[names_h])
    compromise_allocation(table_h, sd = sd, budget = b, criterion = criterion, weights = weights, totals = totals)
  }
  measure <- function(grid) {
    f <- cost_variance_frontier(frame, depot, cost_model,
      n_grid = lapply(grid, function(n) stats::setNames(as.integer(n), names_h)), size = size, strata = strata,
      selection = selection, matrix = matrix, max_length = max_length, max_stops = max_stops,
      n_rep = n_rep, iterations = iterations, seed = seed
    )
    out <- tibble::as_tibble(do.call(rbind, grid), .name_repair = "minimal")
    names(out) <- names_h
    out$cost_mean <- f$cost_mean
    out$cost_sd <- f$cost_sd
    out
  }
  points <- NULL
  fit <- NULL
  costs <- cost_start
  history <- list()
  converged <- FALSE
  alloc <- NULL
  for (it in seq_len(max_iter)) {
    alloc <- if (is.null(fit)) {
      allocate(costs, budget)
    } else {
      fit_budget(budget,
        alloc_at = function(b) tryCatch(allocate(costs, b), error = function(e) NULL),
        real_cost = function(a) surface_G(fit$coef, a$n)
      )
    }
    n <- alloc$n
    grid <- surface_grid(n, big_n)
    seen <- if (is.null(points)) character() else apply(as.matrix(points[, names_h]), 1, paste, collapse = "-")
    grid <- grid[!vapply(grid, paste, character(1), collapse = "-") %in% seen]
    if (length(grid)) {
      points <- rbind(points, measure(grid))
      fit <- fit_cost_surface(as.matrix(points[, names_h]), points$cost_mean)
    }
    history[[it]] <- tibble::tibble(
      round = it, allocation = list(stats::setNames(n, names_h)), cost = surface_G(fit$coef, n),
      max_loss = max(attr(alloc, "loss")), marginal = list(stats::setNames(as.numeric(costs[names_h]), names_h))
    )
    if (it > 1 && identical(history[[it]]$allocation, history[[it - 1]]$allocation)) {
      converged <- TRUE
      break
    }
    costs <- stats::setNames(surface_marginal(fit$coef, n), names_h)
  }
  n <- alloc$n
  attr(alloc, "cost") <- surface_G(fit$coef, n)
  attr(alloc, "budget") <- budget
  attr(alloc, "cost_average") <- surface_G(fit$coef, n) / sum(n)
  attr(alloc, "cost_coef") <- fit$coef
  attr(alloc, "cost_points") <- points
  attr(alloc, "r_squared") <- fit$r_squared
  attr(alloc, "history") <- do.call(rbind, history)
  attr(alloc, "converged") <- converged
  attr(alloc, "currency") <- cost_model$currency
  alloc
}

# Allocations to route around `n`: the whole sample scaled, and each stratum
# moved alone, within [2, N_h].
surface_grid <- function(n, big_n) {
  clip <- function(v) pmin(big_n, pmax(2L, as.integer(round(v))))
  grid <- lapply(c(0.6, 0.8, 1, 1.25, 1.6), function(s) clip(n * s))
  for (k in seq_along(n)) {
    for (s in c(0.6, 1.5)) {
      v <- n
      v[k] <- n[k] * s
      grid <- c(grid, list(clip(v)))
    }
  }
  grid[!duplicated(vapply(grid, paste, character(1), collapse = "-"))]
}

# Least-squares fit of G(n) = c0 + sum_h a_h n_h + b sqrt(sum_h n_h) with
# a_h >= 0 and b >= 0: a term whose coefficient comes out negative is dropped
# and the rest is fitted again.
fit_cost_surface <- function(N, g) {
  X <- cbind(1, N, sqrt(rowSums(N)))
  keep <- rep(TRUE, ncol(X))
  repeat {
    co <- numeric(ncol(X))
    est <- stats::lm.fit(X[, keep, drop = FALSE], g)$coefficients
    est[is.na(est)] <- 0
    co[keep] <- est
    neg <- which(co[-1] < 0) + 1L
    if (!length(neg)) break
    keep[neg[which.min(co[neg])]] <- FALSE
  }
  names(co) <- c("c0", paste0("a_", colnames(N)), "b")
  fitted <- as.numeric(X %*% co)
  ss_tot <- sum((g - mean(g))^2)
  list(coef = co, r_squared = if (ss_tot > 0) 1 - sum((g - fitted)^2) / ss_tot else NA_real_)
}
surface_G <- function(coef, n) {
  H <- length(n)
  coef[[1]] + sum(coef[1 + seq_len(H)] * n) + coef[[H + 2]] * sqrt(sum(n))
}
# Marginal cost of a unit of each stratum, kept positive for the allocation.
surface_marginal <- function(coef, n) {
  H <- length(n)
  marg <- coef[1 + seq_len(H)] + coef[[H + 2]] / (2 * sqrt(sum(n)))
  pmax(marg, 1e-6 * max(surface_G(coef, n) / sum(n), 1e-12))
}
