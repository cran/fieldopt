# Call-backs -------------------------------------------------------------------

#' Route the field work with call-backs
#'
#' A visit does not always complete a unit: nobody is found, or access is
#' refused that day. The unit is then visited again on the next call, up to
#' `max_calls` calls. This function routes every call: the first through all
#' the units, the second through those the first left open, and so on, each
#' call as a routing problem of its own with the same depot and limits (see
#' [route_fieldwork()]). The outcomes are simulated from the contact rate,
#' for planning, or given in `outcomes`, to route what the field reported.
#'
#' Hansen, Hurwitz and Madow (1953, Vol. I, Chapter 6, Section 12) priced the
#' call-backs by adding to the travel among `n` units, `C0 sqrt(n)`, one term
#' per call, `C0 sqrt(q n) + C0 sqrt(q^2 n) + ...`, with `q` the share of
#' units a call leaves open: fewer units, but sparser, so travel falls more
#' slowly than the number of visits. `expected` holds those multipliers for
#' comparison with what the routing finds; the routing also accounts for the
#' trips from the depot, the route limits and the actual places of the units
#' left open.
#'
#' With a cost model, `per_travel` and `per_route` are charged on every
#' call, `per_unit` on every visit (completed or not), and `per_interview`
#' only for the units completed.
#'
#' @inheritParams route_fieldwork
#' @param contact_rate Probability that a visit completes the unit: a single
#'   number, or a vector named by unit.
#' @param max_calls Maximum number of calls to a unit (1 for no call-backs).
#' @param outcomes Optional outcomes instead of simulated ones: a vector
#'   named by unit with the call that completes it (`NA` for a unit still
#'   open after `max_calls`).
#' @param seed Seed of the solver (advanced by one at each call).
#' @param outcome_seed Seed of the simulated outcomes.
#' @param certify Seconds allowed to prove each call's tour optimal, as in
#'   [route_fieldwork()]; off by default.
#' @return An object of class `fieldopt_callbacks`: `calls` (a tibble with
#'   one row per call: `call`, `visited`, `completed`, `open` after the call,
#'   `routes`, `travel`, `lower_bound`, `gap` and, with a cost model,
#'   `cost`), `routes` (the `fieldopt_routes` of each call), `outcome` (a
#'   tibble with `unit` and `completed_at`), `total` (travel over the calls),
#'   `visits`, `n_units`, `completed`, `completion` (share completed),
#'   `expected` (the multipliers of Hansen, Hurwitz and Madow for a single
#'   contact rate: `visits`, `travel`, `completed`), `cost` (when a model is
#'   given) and the inputs. `tidy()`, `glance()` and `autoplot()` are
#'   available.
#' @references Hansen, M. H., Hurwitz, W. N. and Madow, W. G. (1953). *Sample
#'   Survey Methods and Theory*, Vol. I, Chapter 6, Sections 11-15. Wiley.
#' @export
#' @examples
#' set.seed(1)
#' pts <- data.frame(
#'   unit = c("depot", paste0("s", 1:30)),
#'   x = c(5, runif(30, 0, 10)), y = c(5, runif(30, 0, 10))
#' )
#' m <- travel_matrix(pts, method = "euclidean")
#' cb <- route_callbacks(m,
#'   units = paste0("s", 1:30), depot = "depot", contact_rate = 0.6,
#'   max_calls = 3, iterations = 30
#' )
#' cb
#' cb$calls
route_callbacks <- function(matrix, units, depot, contact_rate = 0.7, max_calls = 3, outcomes = NULL,
                            max_length = Inf, max_stops = Inf, service_time = 0, demand = 0, capacity = Inf,
                            iterations = 200, time_limit = NULL, certify = 0, alpha = 0.3, seed = 1,
                            outcome_seed = seed, cost_model = NULL) {
  inp <- routing_inputs(
    matrix, units, depot, max_length, max_stops, service_time, demand, capacity,
    iterations, time_limit, certify, alpha, seed
  )
  nm <- inp$nm
  u <- inp$u
  d <- inp$d
  if (!length(u)) cli::cli_abort("{.arg units} must have at least one unit.")
  if (!is.numeric(max_calls) || length(max_calls) != 1L || is.na(max_calls) || max_calls < 1 || max_calls != round(max_calls)) {
    cli::cli_abort("{.arg max_calls} must be a whole number of at least 1.")
  }
  if (!is.null(cost_model) && !inherits(cost_model, "field_cost_model")) cli::cli_abort("{.arg cost_model} must come from {.fn field_cost_model}.")
  max_calls <- as.integer(max_calls)
  contact <- contact_vector(contact_rate, nm[u])
  if (is.null(outcomes)) {
    check_seed(outcome_seed, "outcome_seed")
    at <- simulate_calls_rs(contact, max_calls, outcome_seed)
  } else {
    if (is.null(names(outcomes)) || !all(nm[u] %in% names(outcomes))) cli::cli_abort("{.arg outcomes} must be named by unit and cover every unit.")
    at <- outcomes[nm[u]]
    at[is.na(at)] <- 0
    if (!is.numeric(at) || any(at < 0 | at > max_calls | at != round(at))) cli::cli_abort("{.arg outcomes} must be calls from 1 to {.arg max_calls} = {max_calls}, or {.code NA}.")
    at <- as.integer(at)
  }
  fixed <- if (!is.null(cost_model) && cost_model$per_route > 0 && cost_model$per_travel > 0) cost_model$per_route / cost_model$per_travel else 0
  res <- route_calls_rs(
    as.numeric(t(unclass(matrix))), nrow(matrix), d - 1L, -1, fixed, u - 1L, inp$service, inp$demand, as.numeric(max_length),
    as.numeric(max_stops), as.numeric(capacity), as.integer(iterations), if (is.null(time_limit)) Inf else as.numeric(time_limit),
    as.numeric(certify), alpha, seed, at, max_calls
  )
  limits <- c(max_length = max_length, max_stops = max_stops, capacity = capacity)
  by_call <- lapply(res$calls, function(cl) {
    r <- routes_object(matrix, lapply(cl$routes, function(v) nm[v + 1L]), nm[d], inp$service, inp$demand, limits,
      lower_bound = cl$lower_bound, optimal = cl$optimal, best_iteration = cl$best_iteration
    )
    if (!is.null(cost_model)) {
      r$cost <- cost_of_call(cost_model, r$total, cl$visited + 1L, cl$completed + 1L, r$n_routes)
      r$cost_model <- cost_model
    }
    r
  })
  n_completed <- vapply(res$calls, function(cl) length(cl$completed), integer(1))
  n_visited <- vapply(res$calls, function(cl) length(cl$visited), integer(1))
  calls <- tibble::tibble(
    call = seq_along(by_call), visited = n_visited, completed = n_completed, open = n_visited - n_completed,
    routes = vapply(by_call, function(r) r$n_routes, integer(1)), travel = vapply(by_call, function(r) r$total, numeric(1)),
    lower_bound = vapply(by_call, function(r) r$lower_bound, numeric(1)), gap = vapply(by_call, function(r) r$gap, numeric(1))
  )
  out <- list(
    calls = calls, routes = by_call,
    outcome = tibble::tibble(unit = nm[u], completed_at = ifelse(at == 0L, NA_integer_, at)),
    total = res$total, visits = res$visits, n_units = length(u), completed = sum(at > 0L), completion = mean(at > 0L),
    expected = if (length(unique(contact)) == 1L) callback_factors_rs(contact[1], max_calls) else NULL,
    contact_rate = contact_rate, max_calls = max_calls, simulated = is.null(outcomes), depot = nm[d],
    travel_unit = attr(matrix, "unit")
  )
  if (!is.null(cost_model)) {
    parts <- do.call(rbind, lapply(by_call, function(r) r$cost))
    out$calls$cost <- parts[, "total"]
    out$cost <- colSums(parts)
    out$cost_model <- cost_model
  }
  structure(out, class = "fieldopt_callbacks")
}

# Contact probabilities of the units `unit_names`, from a single number or a
# vector named by unit.
contact_vector <- function(contact_rate, unit_names, arg = "contact_rate") {
  if (!is.numeric(contact_rate) || anyNA(contact_rate) || any(contact_rate < 0 | contact_rate > 1)) {
    cli::cli_abort("{.arg {arg}} must be probabilities between 0 and 1.")
  }
  if (length(contact_rate) == 1L) {
    return(rep(as.numeric(contact_rate), length(unit_names)))
  }
  if (is.null(names(contact_rate)) || !all(unit_names %in% names(contact_rate))) {
    cli::cli_abort("{.arg {arg}} must be a single number or a vector named by unit that covers every unit.")
  }
  as.numeric(contact_rate[unit_names])
}

# Cost of one call: travel and routes, a visit cost for every unit visited,
# interviews only at the units completed.
cost_of_call <- function(model, travel_total, visited, completed, n_routes) {
  ipu <- model$interviews_per_unit
  interviews <- if (is.function(ipu)) sum(ipu(completed)) else if (length(ipu) == 1L) ipu * length(completed) else sum(ipu[completed])
  parts <- c(
    travel = model$per_travel * travel_total, routes = model$per_route * n_routes, units = model$per_unit * length(visited),
    interviews = model$per_interview * interviews
  )
  c(parts, total = sum(parts))
}

# Expected share of units completed after `max_calls` calls.
completion_rate <- function(contact, max_calls) mean(1 - (1 - contact)^max_calls)

# The sample of the units completed, for estimation: the units left open are
# dropped and the inclusion probabilities are multiplied by the completion
# rate of their stratum (response taken as a further phase of sampling with
# the same probability within a stratum).
completed_sample <- function(sample, open_units) {
  open <- sample$sampled & sample$unit %in% open_units
  strata <- attr(sample, "strata")
  h <- if (is.null(strata)) rep("all", nrow(sample)) else as.character(sample[[strata]])
  rate <- tapply(!open[sample$sampled], h[sample$sampled], mean)
  rate_i <- as.numeric(rate[h])
  rate_i[is.na(rate_i)] <- 1
  sample$pi <- sample$pi * rate_i
  sample$sampled <- sample$sampled & !open
  rep_mat <- attr(sample, "replicates")
  if (!is.null(rep_mat)) {
    rep_mat[open, ] <- FALSE
    attr(sample, "replicates") <- rep_mat
    attr(sample, "pi_replicate") <- attr(sample, "pi_replicate") * rate_i
  }
  sample
}

#' @export
print.fieldopt_callbacks <- function(x, ...) {
  cli::cli_h1("Field routes with call-backs")
  cli::cli_text(
    "{x$n_units} unit{?s} from {.val {x$depot}}, at most {x$max_calls} call{?s}",
    "{if (x$simulated) ' (simulated outcomes)' else ' (given outcomes)'}: ",
    "{x$visits} visits, {x$completed} completed ({signif(100 * x$completion, 3)}%), total travel {signif(x$total, 4)} {x$travel_unit}."
  )
  for (k in seq_len(nrow(x$calls))) {
    cl <- x$calls[k, ]
    bound <- if (isTRUE(x$routes[[k]]$optimal)) ", proven optimal" else if (is.na(cl$gap)) "" else paste0(", gap ", signif(100 * cl$gap, 3), "% to the lower bound")
    cli::cli_text("Call {cl$call}: {cl$visited} visited, {cl$completed} completed, {cl$routes} route{?s}, travel {signif(cl$travel, 4)}{bound}.")
  }
  first <- x$calls$travel[1]
  if (nrow(x$calls) > 1 && first > 0) {
    hhm <- if (is.null(x$expected)) "" else paste0(" (Hansen, Hurwitz and Madow's square-root terms give ", signif(x$expected$travel, 3), "; visits are ", signif(x$visits / x$n_units, 3), " per unit)")
    cli::cli_text("Travel is {signif(x$total / first, 3)} times that of the first call{hhm}.")
  }
  if (!is.null(x$cost)) cli::cli_text("Cost ({x$cost_model$currency}): travel {signif(x$cost[['travel']], 4)} + routes {signif(x$cost[['routes']], 4)} + visits {signif(x$cost[['units']], 4)} + interviews {signif(x$cost[['interviews']], 4)} = {signif(x$cost[['total']], 4)}.")
  invisible(x)
}

#' @rdname route_callbacks
#' @param x,object A `fieldopt_callbacks`.
#' @param ... Unused.
#' @method tidy fieldopt_callbacks
#' @export
tidy.fieldopt_callbacks <- function(x, ...) {
  do.call(rbind, lapply(seq_along(x$routes), function(k) {
    r <- x$routes[[k]]$routes
    tibble::tibble(call = k, route = r$route, stop = r$stop, unit = r$unit, completed = x$outcome$completed_at[match(r$unit, x$outcome$unit)] %in% k)
  }))
}

#' @rdname route_callbacks
#' @method glance fieldopt_callbacks
#' @export
glance.fieldopt_callbacks <- function(x, ...) {
  out <- tibble::tibble(
    n_units = x$n_units, calls = nrow(x$calls), visits = x$visits, completed = x$completed, completion = x$completion,
    routes = sum(x$calls$routes), travel = x$total, travel_first_call = x$calls$travel[1]
  )
  if (!is.null(x$cost)) out$cost <- x$cost[["total"]]
  out
}

#' @rdname route_callbacks
#' @exportS3Method ggplot2::autoplot fieldopt_callbacks
autoplot.fieldopt_callbacks <- function(object, ...) {
  first <- object$routes[[1]]
  co <- first$coords
  geo <- identical(first$method, "haversine")
  xy <- function(u) {
    p <- co[match(u, co$unit), c("a", "b")]
    if (geo) data.frame(x = p$b, y = p$a) else data.frame(x = p$a, y = p$b)
  }
  label <- function(k) factor(paste("call", k), levels = paste("call", seq_along(object$routes)))
  segs <- do.call(rbind, lapply(seq_along(object$routes), function(k) {
    r <- object$routes[[k]]
    do.call(rbind, lapply(seq_len(r$n_routes), function(j) {
      p <- xy(c(r$depot, r$routes$unit[r$routes$route == j], r$depot))
      data.frame(call = label(k), route = factor(j), x = p$x[-nrow(p)], y = p$y[-nrow(p)], xend = p$x[-1], yend = p$y[-1])
    }))
  }))
  pts <- do.call(rbind, lapply(seq_along(object$routes), function(k) {
    u <- object$routes[[k]]$units
    cbind(xy(u), call = label(k), completed = object$outcome$completed_at[match(u, object$outcome$unit)] %in% k)
  }))
  dep <- xy(object$depot)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = segs, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend, colour = .data$route), linewidth = 0.6) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$x, y = .data$y, shape = .data$completed), size = 2) +
    ggplot2::geom_point(data = dep, ggplot2::aes(x = .data$x, y = .data$y), shape = 17, size = 3.5, colour = "#B4432B") +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "completed", `FALSE` = "left open"), name = NULL) +
    ggplot2::facet_wrap(ggplot2::vars(.data$call)) +
    ggplot2::labs(x = if (geo) "longitude" else "x", y = if (geo) "latitude" else "y", colour = "route") +
    (if (geo) ggplot2::coord_quickmap() else ggplot2::coord_equal()) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}
