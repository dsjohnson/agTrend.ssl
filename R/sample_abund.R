################################################################################
### Simulate missing counts
################################################################################
#' @title Sample missing counts
#' @description Using a fitted GAM SSL model (see [fit.gam()]) and the data used
#' for fitting, missing survey counts are imputed from the approximate posterior
#' predictive distribution for aggregated trend and abundance analysis.
#' @param fit A fitted model object from a call to [fit.gam()].
#' @param data Data frame used for model fitting.
#' @param yrs Years used for simulation. Defaults to the full sequence of years
#' from `min(data$year)` to `max(data$year)`, or can be any subset of years.
#' @param size Sample size of the random imputation draws. Defaults to `1000`.
#' @param add.site.data Optional data frame with one row per `site` containing
#' additional grouping or metadata columns. Site-constant covariates already in
#' the model formula (e.g., `region`) are promoted automatically.
#' @param keep.par Logical. Should the posterior draws of `mu`, `p`, and `phi`
#' be retained in the output? Defaults to `FALSE`.
#' @param debug Logical. Enter `browser()` upon execution. Defaults to `FALSE`.
#' @param ncores Integer number of cores passed to [mvnfast::rmvn()]. Defaults to `1L`.
#' @author Devin S. Johnson
#' @export
sample.abund <- function(fit,
                         data,
                         yrs,
                         size = 1000,
                         add.site.data = NULL,
                         keep.par = FALSE,
                         debug = FALSE,
                         ncores = 1L) {
  if (debug) browser()

  obl.corr <- isTRUE(attr(fit, "obl.corr"))
  ff <- mgcv::interpret.gam(fit$formula)$pred.formula
  all_form_vars <- setdiff(all.vars(ff), "count")
  term_vars <- intersect(attr(stats::terms(ff), "term.labels"), colnames(data))
  model_vars <- unique(c(all_form_vars, term_vars))

  req_cols <- unique(c("site", "year", "count", model_vars))
  if (obl.corr) req_cols <- unique(c(req_cols, "obl"))
  missing_cols <- setdiff(req_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("Missing required column(s) in `data`: ", paste(missing_cols, collapse = ", "))
  }

  data_sub <- data[, req_cols, drop = FALSE]
  data_sub <- dplyr::arrange(data_sub, .data$site, .data$year)
  if (anyDuplicated(data_sub[, c("site", "year")])) {
    stop("Duplicate `(site, year)` rows found in `data`. Each site must have at most one row per year.")
  }

  if (missing(yrs) || is.null(yrs)) {
    yrs <- seq(min(data_sub$year), max(data_sub$year))
  } else {
    yrs <- sort(unique(yrs))
  }
  n_yrs <- length(yrs)
  yr_chr <- as.character(yrs)

  # Identify site-level covariates and construct the full site x year prediction grid once
  site_covars <- setdiff(model_vars, c("site", "year", "obl"))
  site_tbl <- data_sub %>%
    dplyr::select(dplyr::all_of(c("site", site_covars))) %>%
    dplyr::distinct()
  if (anyDuplicated(site_tbl$site)) {
    stop("Covariates in the GAM other than `year` and `obl` must have a single unique value per `site`.")
  }
  n_sites <- nrow(site_tbl)

  grid <- site_tbl[rep(seq_len(n_sites), each = n_yrs), , drop = FALSE]
  grid$year <- rep(yrs, times = n_sites)

  obs_cols <- if (obl.corr) c("site", "year", "count", "obl") else c("site", "year", "count")
  grid <- dplyr::left_join(grid, data_sub[, obs_cols, drop = FALSE], by = c("site", "year"))
  if (obl.corr) {
    grid$obl <- ifelse(is.na(grid$obl), 0, grid$obl)
  }

  # Align factor levels with the fitted GAM and evaluate lpmatrix in a single call
  newdata_pred <- grid
  if (!is.null(fit$var.summary)) {
    for (v in intersect(names(fit$var.summary), colnames(newdata_pred))) {
      if (is.factor(fit$var.summary[[v]])) {
        newdata_pred[[v]] <- factor(newdata_pred[[v]], levels = levels(fit$var.summary[[v]]))
      }
    }
  }
  X_all <- stats::predict(fit, newdata = newdata_pred, type = "lpmatrix")

  ### GAM parameters & linear predictor column indices
  b <- stats::coef(fit)
  V <- stats::vcov(fit, unconditional = TRUE)

  lpi <- attr(X_all, "lpi")
  if (!is.null(lpi) && length(lpi) >= 3L) {
    mu.idx  <- lpi[[1]]
    p.idx   <- lpi[[2]]
    phi.idx <- lpi[[3]]
  } else {
    p.idx   <- c(grep("\\(Intercept\\)\\.1$", names(b)), grep("\\.1\\(", names(b)))
    phi.idx <- c(grep("\\(Intercept\\)\\.2$", names(b)), grep("\\.2\\(", names(b)))
    mu.idx  <- setdiff(seq_along(b), c(p.idx, phi.idx))
  }

  ### Sample parameter draws
  b.smp <- mvnfast::rmvn(size, b, V, ncores = as.integer(max(1L, ncores)))
  if (is.null(dim(b.smp))) {
    b.smp <- matrix(b.smp, nrow = size)
  }
  b.mu  <- b.smp[, mu.idx, drop = FALSE]
  b.p   <- b.smp[, p.idx, drop = FALSE]
  b.phi <- b.smp[, phi.idx, drop = FALSE]

  p_linkinv <- if (!is.null(fit$family$linfo) &&
                   length(fit$family$linfo) >= 2L &&
                   is.function(fit$family$linfo[[2]]$linkinv)) {
    fit$family$linfo[[2]]$linkinv
  } else {
    function(eta) 1.01 + 0.98 * stats::plogis(eta)
  }

  ### Simulate site-by-site posterior predictive & realized count matrices
  inner_cols <- if (obl.corr) c("year", "count", "obl") else c("year", "count")
  data_list  <- vector("list", n_sites)
  surv_list  <- vector("list", n_sites)
  Npred_list <- vector("list", n_sites)
  Nreal_list <- vector("list", n_sites)
  mu_list    <- if (keep.par) vector("list", n_sites) else NULL
  p_list     <- if (keep.par) vector("list", n_sites) else NULL
  phi_list   <- if (keep.par) vector("list", n_sites) else NULL

  for (s in seq_len(n_sites)) {
    rows_s <- ((s - 1L) * n_yrs + 1L):(s * n_yrs)
    df_s <- dplyr::as_tibble(grid[rows_s, inner_cols, drop = FALSE])
    attr(df_s, "obl.corr") <- obl.corr
    data_list[[s]] <- df_s
    surv_list[[s]] <- unique(df_s$year[!is.na(df_s$count)])

    X_mu_s  <- X_all[rows_s, mu.idx, drop = FALSE]
    X_p_s   <- unique(X_all[rows_s, p.idx, drop = FALSE])
    X_phi_s <- unique(X_all[rows_s, phi.idx, drop = FALSE])

    mu_s  <- exp(tcrossprod(b.mu, X_mu_s))
    p_s   <- p_linkinv(tcrossprod(b.p, X_p_s))
    phi_s <- exp(tcrossprod(b.phi, X_phi_s))

    Np_s <- draw.tw(mu = mu_s, p = p_s, phi = phi_s)
    colnames(Np_s) <- yr_chr
    Nr_s <- get.real(N.pred = Np_s, data = df_s)
    colnames(Nr_s) <- yr_chr

    Npred_list[[s]] <- Np_s
    Nreal_list[[s]] <- Nr_s

    if (keep.par) {
      colnames(mu_s) <- yr_chr
      mu_list[[s]]  <- mu_s
      p_list[[s]]   <- p_s
      phi_list[[s]] <- phi_s
    }
  }

  pred.data <- dplyr::tibble(
    site = site_tbl$site,
    data = data_list,
    surv.times = surv_list
  )
  if (keep.par) {
    pred.data$mu  <- mu_list
    pred.data$p   <- p_list
    pred.data$phi <- phi_list
  }
  pred.data$N.pred <- Npred_list
  pred.data$N.real <- Nreal_list

  if (length(site_covars) > 0L) {
    pred.data <- dplyr::bind_cols(pred.data, site_tbl[, site_covars, drop = FALSE])
  }

  if (!is.null(add.site.data)) {
    if (!"site" %in% colnames(add.site.data)) {
      stop("`add.site.data` must contain a column named 'site'.")
    }
    add.site.data <- dplyr::distinct(add.site.data)
    if (anyDuplicated(add.site.data$site)) {
      stop("`add.site.data` contains multiple conflicting rows for at least one 'site'.")
    }
    overlap <- intersect(setdiff(colnames(add.site.data), "site"), setdiff(colnames(pred.data), "site"))
    if (length(overlap) > 0L) {
      pred.data <- dplyr::select(pred.data, -dplyr::all_of(overlap))
    }
    pred.data <- dplyr::left_join(pred.data, add.site.data, by = "site")
  }

  rm.col <- which(colnames(pred.data$data[[1]]) %in% colnames(pred.data))
  if (length(rm.col) > 0L) {
    pred.data$data <- purrr::map(pred.data$data, ~ .x[, -rm.col, drop = FALSE])
  }

  attr(pred.data, "site.level") <- TRUE
  return(pred.data)
}
