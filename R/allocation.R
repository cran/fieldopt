# Multivariate allocation ------------------------------------------------------

#' Cost-aware allocation for several study variables
#'
#' Minimum cost `sum c_h n_h` such that the variance of the estimated total
#' of every study variable is at most its target (Bethel 1989; Chromy 1987).
#' This is [frame_allocation()] with one constraint per variable: a survey
#' that must estimate several crops, or a crop and the number of farms, with
#' stated precisions. The multipliers tell which constraints bind.
#'
#' Precision is often required for parts of the population as well as for
#' the whole (each region and the country). With `domain` naming the domain
#' of every stratum, `domain_cv` (or `domain_variance`) sets a target for the
#' total of each variable **in every domain**: one more constraint per
#' variable and domain, on the strata of that domain alone. The targets for
#' the whole population are then optional. The domain totals that the
#' coefficients of variation refer to come from the stratum means in `mean`.
#'
#' @param strata Data frame with columns `size`, `cost`, optionally `stratum`,
#'   and one standard-deviation column per study variable.
#' @param sd Names of the standard-deviation columns, one per variable.
#' @param target_variance Target variance of each variable's total, in the
#'   order of `sd` (give this or `target_cv`; neither is needed when domain
#'   targets are given).
#' @param target_cv Target coefficient of variation of each total; needs
#'   `totals` (or `mean`).
#' @param totals Population totals of the variables, for `target_cv`.
#' @param domain Optional column of `strata` with the domain of each stratum
#'   (strata are nested in domains).
#' @param domain_cv Target coefficient of variation of each variable's total
#'   within every domain: one number for all variables or one per variable;
#'   needs `mean`.
#' @param domain_variance Target variance of each variable's total within
#'   every domain, instead of `domain_cv`: one number or one per variable.
#' @param mean Names of the columns with the stratum means of the variables,
#'   in the order of `sd`: the total of a domain is `sum(size * mean)` over
#'   its strata.
#' @return The strata with a column `n`, of class
#'   `fieldopt_multi_allocation`, with attributes `cost`, `targets`,
#'   `attained` (variance of each variable), `multipliers`, `bounded`. With
#'   domains, the targets of the domains are named `variable[domain]` and
#'   the attribute `constraints` is a tibble with one row per target
#'   (`variable`, `domain`, `target`, `attained`, `cv`, `multiplier`).
#' @references Bethel, J. (1989). Sample allocation in multivariate surveys.
#'   *Survey Methodology*, 15, 47-57. Chromy, J. R. (1987). Design optimization
#'   with multiple objectives. *Proceedings of the Survey Research Methods
#'   Section, ASA*, 194-199.
#' @export
#' @examples
#' strata <- data.frame(
#'   stratum = c("high", "mid", "low"), size = c(300, 800, 2000),
#'   cost = c(250, 180, 150), sd_corn = c(40, 25, 8), sd_cattle = c(15, 30, 12)
#' )
#' multivariate_allocation(strata,
#'   sd = c("sd_corn", "sd_cattle"),
#'   target_cv = c(0.05, 0.08), totals = c(90000, 60000)
#' )
#' # a target for the whole and one for every region
#' regions <- data.frame(
#'   stratum = c("n-high", "n-low", "s-high", "s-low"),
#'   region = c("north", "north", "south", "south"),
#'   size = c(200, 900, 400, 1500), cost = c(260, 170, 220, 140),
#'   sd_corn = c(40, 9, 30, 6), mean_corn = c(90, 12, 70, 10)
#' )
#' multivariate_allocation(regions,
#'   sd = "sd_corn", mean = "mean_corn",
#'   target_cv = 0.03, domain = "region", domain_cv = 0.04
#' )
multivariate_allocation <- function(strata, sd, target_variance = NULL, target_cv = NULL, totals = NULL,
                                    domain = NULL, domain_cv = NULL, domain_variance = NULL, mean = NULL) {
  here <- environment()
  strata <- tibble::as_tibble(strata)
  for (col in c("size", "cost", sd, mean, domain)) if (!col %in% names(strata)) cli::cli_abort("{.arg strata} needs a column {.field {col}}.")
  J <- length(sd)
  if (!is.null(mean) && length(mean) != J) cli::cli_abort("{.arg mean} needs one column per variable in {.arg sd}.")
  per_variable <- function(x, arg) {
    if (!is.numeric(x) || anyNA(x) || any(x <= 0) || !length(x) %in% c(1L, J)) cli::cli_abort("{.arg {arg}} must be one positive number, or one per variable in {.arg sd}.", call = here)
    rep_len(as.numeric(x), J)
  }
  with_domains <- !is.null(domain_cv) || !is.null(domain_variance)
  if (with_domains) {
    if (is.null(domain)) cli::cli_abort("Domain targets need {.arg domain}, the column with the domain of each stratum.")
    if (!is.null(domain_cv) && !is.null(domain_variance)) cli::cli_abort("Give only one of {.arg domain_cv} and {.arg domain_variance}.")
    if (!is.null(domain_cv) && is.null(mean)) cli::cli_abort("{.arg domain_cv} needs {.arg mean}, the columns with the stratum means.")
    if (anyNA(strata[[domain]])) cli::cli_abort("The domain of a stratum must not be missing.")
  } else if (!is.null(domain)) {
    cli::cli_abort("{.arg domain} needs a target: {.arg domain_cv} or {.arg domain_variance}.")
  }
  overall <- !is.null(target_variance) || !is.null(target_cv)
  if (!is.null(target_variance) && !is.null(target_cv) || (!overall && !with_domains)) {
    cli::cli_abort("Give exactly one of {.arg target_variance} and {.arg target_cv}.")
  }
  S <- as.matrix(strata[, sd])
  storage.mode(S) <- "double"
  M <- if (is.null(mean)) NULL else as.matrix(strata[, mean])
  if (!is.null(target_cv)) {
    if (is.null(totals) && !is.null(M)) totals <- colSums(strata$size * M)
    if (is.null(totals) || length(totals) != J) cli::cli_abort("{.arg target_cv} needs {.arg totals}, one per variable.")
    target_variance <- (target_cv * totals)^2
  }
  if (overall && length(target_variance) != J) cli::cli_abort("One target per variable in {.arg sd} is needed.")
  # one constraint per row: the variable, its domain (NA for the whole
  # population), the target and the total it refers to
  cons <- if (overall) {
    tibble::tibble(variable = sd, domain = NA_character_, j = seq_len(J), target = as.numeric(target_variance), total = if (is.null(totals)) NA_real_ else as.numeric(totals))
  } else {
    NULL
  }
  if (with_domains) {
    dom <- as.character(strata[[domain]])
    levels_d <- unique(dom)
    dv <- if (is.null(domain_variance)) NULL else per_variable(domain_variance, "domain_variance")
    dc <- if (is.null(domain_cv)) NULL else per_variable(domain_cv, "domain_cv")
    by_domain <- do.call(rbind, lapply(levels_d, function(d) {
      total <- if (is.null(M)) rep(NA_real_, J) else colSums(strata$size[dom == d] * M[dom == d, , drop = FALSE])
      if (!is.null(dc) && any(total == 0)) cli::cli_abort("The total of {.val {sd[total == 0]}} in domain {.val {d}} is zero: its coefficient of variation is undefined.", call = here)
      tibble::tibble(variable = sd, domain = d, j = seq_len(J), target = if (is.null(dv)) as.numeric((dc * total)^2) else dv, total = as.numeric(total))
    }))
    cons <- rbind(cons, by_domain)
  }
  # the standard deviations of a domain constraint are those of its strata, zero elsewhere
  S_all <- vapply(seq_len(nrow(cons)), function(k) {
    if (is.na(cons$domain[k])) S[, cons$j[k]] else ifelse(dom == cons$domain[k], S[, cons$j[k]], 0)
  }, numeric(nrow(strata)))
  S_all <- matrix(S_all, nrow = nrow(strata))
  # a variable without variance in a domain needs no sample there
  cons_used <- which(colSums(S_all^2) > 0)
  if (!length(cons_used)) cli::cli_abort("Every variable has zero standard deviation; nothing to allocate.")
  res <- allocate_multi_rs(
    as.integer(strata$size), as.numeric(strata$cost), as.numeric(t(S_all[, cons_used, drop = FALSE])),
    as.numeric(cons$target[cons_used])
  )
  strata$n <- res$n
  if (!"stratum" %in% names(strata)) strata$stratum <- paste0("h", seq_len(nrow(strata)))
  label <- ifelse(is.na(cons$domain), cons$variable, paste0(cons$variable, "[", cons$domain, "]"))
  attained <- multipliers <- numeric(nrow(cons))
  attained[cons_used] <- res$attained
  multipliers[cons_used] <- res$multipliers
  multipliers[multipliers < 1e-8 * max(multipliers)] <- 0 # still decaying when the solver stopped: slack
  cons$attained <- attained
  cons$cv <- sqrt(attained) / abs(cons$total)
  cons$multiplier <- multipliers
  structure(strata,
    class = c("fieldopt_multi_allocation", class(strata)), cost = res$cost,
    targets = stats::setNames(cons$target, label), attained = stats::setNames(attained, label),
    multipliers = stats::setNames(multipliers, label), bounded = res$bounded,
    constraints = if (with_domains) cons[, c("variable", "domain", "target", "attained", "cv", "multiplier")] else NULL
  )
}

#' @export
print.fieldopt_multi_allocation <- function(x, ...) {
  cli::cli_h1("Multivariate allocation")
  cli::cli_text("Minimum cost {signif(attr(x, 'cost'), 4)} for {length(attr(x, 'targets'))} target{?s}{if (attr(x, 'bounded')) ' (a bound on n_h was active)' else ''}.")
  for (v in names(attr(x, "targets"))) {
    cli::cli_text("{v}: target {signif(attr(x, 'targets')[[v]], 4)}, attained {signif(attr(x, 'attained')[[v]], 4)}{if (attr(x, 'multipliers')[[v]] > 0) ' (binding)' else ''}.")
  }
  print(tibble::as_tibble(unclass(x))[, c("stratum", "size", "cost", "n")])
  invisible(x)
}

#' @rdname allocation-methods
#' @method tidy fieldopt_multi_allocation
#' @export
tidy.fieldopt_multi_allocation <- function(x, ...) {
  d <- tibble::as_tibble(unclass(x))
  d$cost_total <- d$cost * d$n
  d[, c("stratum", "size", "cost", "n", "cost_total", setdiff(names(d), c("stratum", "size", "cost", "n", "cost_total")))]
}

#' @rdname allocation-methods
#' @method glance fieldopt_multi_allocation
#' @export
glance.fieldopt_multi_allocation <- function(x, ...) {
  cons <- attr(x, "constraints")
  if (!is.null(cons)) {
    cons$n <- sum(x$n)
    cons$cost <- attr(x, "cost")
    cons$bounded <- attr(x, "bounded")
    return(cons)
  }
  tibble::tibble(
    variable = names(attr(x, "targets")), target = as.numeric(attr(x, "targets")), attained = as.numeric(attr(x, "attained")),
    multiplier = as.numeric(attr(x, "multipliers")), n = sum(x$n), cost = attr(x, "cost"), bounded = attr(x, "bounded")
  )
}
