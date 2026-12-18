################################################################################
### Summarize simulated counts
################################################################################
#' @title Summarize count posterior distributions
#' @description Summarizes the posterior predictive and realized count
#' distributions for each site or aggregation group.
#' @param x A data frame created with [sample.abund()] or [ag.abund()].
#' @param ci.prob Probability level for highest posterior density (HPD) credible
#' intervals. Defaults to `0.9`.
#' @param stat Point estimate summary statistic: `"median"` (the default, robust
#' to skewed tails) or `"mean"` (additive across site, regional, and total levels).
#' @author Devin S. Johnson
#' @export
ag.summary <- function(x, ci.prob = 0.9, stat = c("median", "mean")) {
  stat <- match.arg(stat)
  if (!is.numeric(ci.prob) || length(ci.prob) != 1L || ci.prob <= 0 || ci.prob >= 1) {
    stop("`ci.prob` must be a single probability strictly between 0 and 1.")
  }

  site.level <- attr(x, "site.level")
  if (is.null(site.level)) {
    site.level <- "data" %in% colnames(x)
  }

  drop_cols <- intersect(c("surv.times", "N.pred", "N.real", "mu", "p", "phi"), colnames(x))
  df <- dplyr::select(x, -dplyr::all_of(drop_cols))

  df$est.pred <- purrr::map(x$N.pred, col_est, stat = stat)
  df$se.pred  <- purrr::map(x$N.pred, col_sd)
  df$ci.pred  <- purrr::map(
    x$N.pred,
    hpd_df,
    prob = ci.prob,
    col_names = c("ci.pred.lower", "ci.pred.upper")
  )

  df$est.real <- purrr::map(x$N.real, col_est, stat = stat)
  df$se.real  <- purrr::map(x$N.real, col_sd)
  df$ci.real  <- purrr::map(
    x$N.real,
    hpd_df,
    prob = ci.prob,
    col_names = c("ci.real.lower", "ci.real.upper")
  )

  if (site.level) {
    df <- tidyr::unnest(
      df,
      cols = c("data", "est.pred", "se.pred", "ci.pred", "est.real", "se.real", "ci.real")
    )
  } else {
    ag_cols <- attr(x, "ag.vars")
    if (is.null(ag_cols)) {
      ag_cols <- setdiff(colnames(x), drop_cols)
    }
    yrs <- as.numeric(colnames(x$N.pred[[1]]))
    df$surveyed <- purrr::map(x$surv.times, ~ as.numeric(yrs %in% .x))
    df$year <- rep(list(yrs), nrow(x))
    df <- tidyr::unnest(
      df,
      cols = c("year", "est.pred", "se.pred", "ci.pred", "est.real", "se.real", "ci.real", "surveyed")
    )
    df <- dplyr::relocate(df, "year", .after = dplyr::all_of(ag_cols))
  }

  return(df)
}
