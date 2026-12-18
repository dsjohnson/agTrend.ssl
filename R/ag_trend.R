################################################################################
### Estimate trend
################################################################################
#' @title Estimate trends of aggregated abundance
#' @description Estimates annual percent growth trends over a specified
#' timeframe from samples produced by [sample.abund()] or [ag.abund()].
#' @param x An abundance sample data frame from [sample.abund()] or [ag.abund()].
#' @param timeframe A 2-element numeric vector giving the start and end year of
#' the desired trend estimate, e.g., `timeframe = c(1989, 2019)`.
#' @param ci.prob Probability level for HPD credible intervals. Defaults to `0.9`.
#' @param stat Point estimate summary statistic (`"median"` or `"mean"`). Defaults to `"median"`.
#' @param keep.fitted.samples Logical. Retain full `fitted.pred` and `fitted.real`
#' MCMC matrices in `$sample`? Defaults to `TRUE` (set to `FALSE` to save memory
#' on large site-level runs).
#' @details Returns a named list with elements `growth`, `fitted`, and `sample`:
#' * `growth`: summary table of estimated annual percent growth rates (`Est`, `lower`, `upper`).
#' * `fitted`: summary table of fitted exponential trendline values on the count scale.
#' * `sample`: posterior MCMC draws for `trend.pred`, `growth.pred`, `trend.real`,
#'   `growth.real` (and `fitted.pred` / `fitted.real` when `keep.fitted.samples = TRUE`).
#' @export
#' @author Devin S. Johnson
ag.trend <- function(x,
                     timeframe,
                     ci.prob = 0.9,
                     stat = c("median", "mean"),
                     keep.fitted.samples = TRUE) {
  stat <- match.arg(stat)
  if (!is.numeric(ci.prob) || length(ci.prob) != 1L || ci.prob <= 0 || ci.prob >= 1) {
    stop("`ci.prob` must be a single probability strictly between 0 and 1.")
  }
  if (length(timeframe) != 2L || anyNA(timeframe)) {
    stop("`timeframe` must be a 2-element numeric vector giving c(start_year, end_year).")
  }
  timeframe <- sort(as.numeric(timeframe))

  id_cols <- attr(x, "ag.vars")
  if (is.null(id_cols)) {
    id_cols <- if ("site" %in% colnames(x)) "site" else colnames(x)[1]
  }

  yrs <- as.numeric(colnames(x$N.pred[[1]]))
  idx <- yrs >= timeframe[1] & yrs <= timeframe[2]
  if (sum(idx) < 2L) {
    stop("At least 2 simulated years in `x` must fall within `timeframe`.")
  }
  yrs_sub <- yrs[idx]
  yr_sub_chr <- as.character(yrs_sub)

  # Subset to timeframe first so out-of-window zeros neither trigger warnings nor shift counts
  Np_sub <- purrr::map(x$N.pred, ~ as.matrix(.x)[, idx, drop = FALSE])
  Nr_sub <- purrr::map(x$N.real, ~ as.matrix(.x)[, idx, drop = FALSE])

  zeros.pred <- purrr::map_lgl(Np_sub, ~ any(.x == 0))
  zeros.real <- purrr::map_lgl(Nr_sub, ~ any(.x == 0))
  if (any(zeros.pred | zeros.real)) {
    nms <- apply(x[, id_cols, drop = FALSE], 1L, paste, collapse = " / ")
    warning(
      "There are abundance values of 0 within `timeframe` for: ",
      paste(nms[zeros.pred | zeros.real], collapse = ", "),
      ". Adding '0.5' to allow calculation.",
      call. = FALSE
    )
  }

  ln.Np <- purrr::map2(Np_sub, zeros.pred, ~ log(.x + 0.5 * .y))
  ln.Nr <- purrr::map2(Nr_sub, zeros.real, ~ log(.x + 0.5 * .y))

  # Calendar-year design matrix (equals 1:K for consecutive years; preserves annual slope if gapped)
  H  <- cbind(1, yrs_sub - yrs_sub[1] + 1)
  tP <- H %*% solve(crossprod(H))
  colnames(tP) <- c("(Intercept)", "slope")
  tH <- t(H)
  colnames(tH) <- yr_sub_chr

  trend_pred_raw  <- purrr::map(ln.Np, ~ .x %*% tP)
  fitted_pred_raw <- purrr::map(trend_pred_raw, ~ exp(.x %*% tH))
  growth_pred_raw <- purrr::map(trend_pred_raw, ~ 100 * (exp(.x[, 2]) - 1))

  trend_real_raw  <- purrr::map(ln.Nr, ~ .x %*% tP)
  fitted_real_raw <- purrr::map(trend_real_raw, ~ exp(.x %*% tH))
  growth_real_raw <- purrr::map(trend_real_raw, ~ 100 * (exp(.x[, 2]) - 1))

  id_df <- x[, id_cols, drop = FALSE]

  summ.fitted.pred <- id_df %>%
    dplyr::mutate(
      year = rep(list(yrs_sub), nrow(x)),
      type = "predicted",
      Est  = purrr::map(fitted_pred_raw, col_est, stat = stat),
      CI   = purrr::map(fitted_pred_raw, hpd_df, prob = ci.prob, col_names = c("lower", "upper"))
    ) %>%
    tidyr::unnest(cols = c("year", "Est", "CI"))

  summ.fitted.real <- id_df %>%
    dplyr::mutate(
      year = rep(list(yrs_sub), nrow(x)),
      type = "realized",
      Est  = purrr::map(fitted_real_raw, col_est, stat = stat),
      CI   = purrr::map(fitted_real_raw, hpd_df, prob = ci.prob, col_names = c("lower", "upper"))
    ) %>%
    tidyr::unnest(cols = c("year", "Est", "CI"))

  summary.fitted <- dplyr::bind_rows(summ.fitted.pred, summ.fitted.real)

  est_vec_fn <- if (stat == "mean") base::mean else stats::median

  summ.growth.pred <- id_df %>%
    dplyr::mutate(
      type = "predicted",
      Est  = purrr::map_dbl(growth_pred_raw, est_vec_fn),
      CI   = purrr::map(growth_pred_raw, hpd_df, prob = ci.prob, col_names = c("lower", "upper"))
    ) %>%
    tidyr::unnest(cols = c("CI"))

  summ.growth.real <- id_df %>%
    dplyr::mutate(
      type = "realized",
      Est  = purrr::map_dbl(growth_real_raw, est_vec_fn),
      CI   = purrr::map(growth_real_raw, hpd_df, prob = ci.prob, col_names = c("lower", "upper"))
    ) %>%
    tidyr::unnest(cols = c("CI"))

  summary.growth <- dplyr::bind_rows(summ.growth.pred, summ.growth.real)

  out <- id_df
  out$trend.pred <- purrr::map(trend_pred_raw, coda::mcmc)
  if (keep.fitted.samples) {
    out$fitted.pred <- purrr::map(fitted_pred_raw, coda::mcmc)
  }
  out$growth.pred <- purrr::map(growth_pred_raw, coda::mcmc)

  out$trend.real <- purrr::map(trend_real_raw, coda::mcmc)
  if (keep.fitted.samples) {
    out$fitted.real <- purrr::map(fitted_real_raw, coda::mcmc)
  }
  out$growth.real <- purrr::map(growth_real_raw, coda::mcmc)

  return(list(growth = summary.growth, fitted = summary.fitted, sample = out))
}
