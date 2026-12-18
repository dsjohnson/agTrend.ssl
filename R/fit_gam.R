################################################################################
### Fit agTrend-like model to data
################################################################################
#' @title Fit penalized GAM to each site for missing data imputation
#' @description Takes a processed data frame with counts during survey years
#' for each site and fits a multi-site GAM using a Tweedie location-scale-shape
#' response distribution (`mgcv::twlss`).
#' @param data A data frame containing `site`, `count`, and `year` (plus any
#' additional model covariates and `obl` when `obl.corr = TRUE`).
#' @param obl.corr Logical. Should oblique photo correction be used? Defaults to `FALSE`.
#' @param alt.mod An optional named list overriding one or more default model
#' formulas (`mu.form`, `p.form`, `phi.form`). See Details.
#' @param warn Logical. Should fitting warnings be printed? Defaults to `FALSE`.
#' @param debug Logical. If `TRUE`, enters `browser()` upon execution. Defaults to `FALSE`.
#' @param optimizer Optimizer passed to [mgcv::gam()]. Defaults to `"efs"` (required by `twlss()`).
#' @param nthreads Integer number of threads passed to [mgcv::gam.control()]. Defaults to `1L`.
#' @param ... Extra arguments passed to [mgcv::gam()].
#' @details A penalized GAM model is fit to the data with a Tweedie response
#' distribution. By default, the model formulas are:
#' * `mu.form = count ~ s(year, site, bs = "fs", m = 1)`
#' * `p.form = ~ s(site, bs = "re")`
#' * `phi.form = ~ s(site, bs = "re")`
#'
#' To specify alternative formulas, pass
#' `alt.mod = list(mu.form = ..., p.form = ..., phi.form = ...)` (shorthand names
#' `mu`, `p`, and `phi` are also accepted). Any omitted element falls back to its default.
#'
#' If `obl.corr = TRUE`, an offset of `-0.03903366 * obl` is included to account
#' for the ~3.8% reduction in expected count in oblique photos relative to
#' medium-format vertical photos.
#'
#' @author Devin S. Johnson
#' @export
fit.gam <- function(data,
                    obl.corr = FALSE,
                    alt.mod = NULL,
                    warn = FALSE,
                    debug = FALSE,
                    optimizer = "efs",
                    nthreads = 1L,
                    ...) {
  if (debug) browser()

  default_mod <- list(
    mu.form  = count ~ s(year, site, bs = "fs", m = 1),
    p.form   = ~ s(site, bs = "re"),
    phi.form = ~ s(site, bs = "re")
  )

  if (!is.null(alt.mod)) {
    if (!is.list(alt.mod) || is.null(names(alt.mod)) || any(names(alt.mod) == "")) {
      stop("`alt.mod` must be a named list with elements from c('mu.form', 'p.form', 'phi.form').")
    }
    nms <- names(alt.mod)
    nms[nms == "mu"]  <- "mu.form"
    nms[nms == "p"]   <- "p.form"
    nms[nms == "phi"] <- "phi.form"
    names(alt.mod) <- nms

    bad_nms <- setdiff(nms, names(default_mod))
    if (length(bad_nms) > 0L) {
      stop(
        "Unrecognized element(s) in `alt.mod`: ", paste(bad_nms, collapse = ", "),
        ". Allowed names are 'mu.form', 'p.form', and 'phi.form'."
      )
    }
    for (nm in intersect(names(default_mod), nms)) {
      if (!is.null(alt.mod[[nm]])) {
        default_mod[[nm]] <- alt.mod[[nm]]
      }
    }
  }

  mod <- list(default_mod$mu.form, default_mod$p.form, default_mod$phi.form)

  data <- dplyr::arrange(data, .data$site, .data$year)
  data$site <- factor(data$site)

  # Coerce any character covariates referenced in formulas to factors for mgcv smooth/RE terms
  form_vars <- intersect(unique(unlist(lapply(mod, all.vars))), colnames(data))
  for (v in form_vars) {
    if (is.character(data[[v]])) {
      data[[v]] <- factor(data[[v]])
    }
  }

  ctrl <- mgcv::gam.control(nthreads = as.integer(max(1L, nthreads)))

  if (obl.corr) {
    if (!"obl" %in% colnames(data)) {
      stop("If using oblique photo correction (`obl.corr = TRUE`), 'obl' must be a column in `data`!")
    }
    if (anyNA(data$obl)) {
      stop("Column 'obl' in `data` contains NA values.")
    }
  }

  run_gam <- function() {
    if (obl.corr) {
      mgcv::gam(
        mod,
        offset = -0.03903366 * obl,
        data = data,
        family = mgcv::twlss(),
        select = TRUE,
        method = "REML",
        optimizer = optimizer,
        control = ctrl,
        ...
      )
    } else {
      mgcv::gam(
        mod,
        data = data,
        family = mgcv::twlss(),
        select = TRUE,
        method = "REML",
        optimizer = optimizer,
        control = ctrl,
        ...
      )
    }
  }

  fit_obj <- if (!warn) suppressWarnings(run_gam()) else run_gam()
  attr(fit_obj, "obl.corr") <- isTRUE(obl.corr)
  return(fit_obj)
}
