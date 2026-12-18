make_mock_abund_obj <- function(yrs, N_pred_list, N_real_list = N_pred_list, groups = paste0("G", seq_along(N_pred_list))) {
  yr_chr <- as.character(yrs)
  N_pred_list <- lapply(N_pred_list, function(m) { colnames(m) <- yr_chr; m })
  N_real_list <- lapply(N_real_list, function(m) { colnames(m) <- yr_chr; m })
  out <- dplyr::tibble(
    region     = groups,
    surv.times = rep(list(yrs), length(groups)),
    N.pred     = N_pred_list,
    N.real     = N_real_list
  )
  attr(out, "site.level") <- FALSE
  attr(out, "ag.vars") <- "region"
  out
}

test_that("ag.trend recovers exact annual percent growth for both consecutive and gapped years", {
  # Construct an exact +5%/yr trajectory across biennial (2-year gap) years: 2000, 2002, ..., 2018
  yrs_gap <- seq(2000L, 2018L, by = 2L)
  exact_curve <- 500 * (1.05^(yrs_gap - 2000))
  mat_gap <- matrix(rep(exact_curve, each = 40L), nrow = 40L, ncol = length(yrs_gap))

  obj_gap <- make_mock_abund_obj(yrs_gap, list(mat_gap), groups = "BIENNIAL")
  tr_gap  <- ag.trend(obj_gap, timeframe = c(2000, 2018), ci.prob = 0.95)

  pred_growth <- tr_gap$growth$Est[tr_gap$growth$type == "predicted"]
  expect_equal(pred_growth, 5.0, tolerance = 1e-10)

  pred_fitted <- tr_gap$fitted$Est[tr_gap$fitted$type == "predicted"]
  expect_equal(pred_fitted, exact_curve, tolerance = 1e-8)
})

test_that("ag.trend scopes zero-count handling strictly to timeframe and formats multi-group warnings", {
  yrs <- 2010:2015
  curve <- 100 * (1.02^(yrs - 2010))
  mat1 <- matrix(rep(curve, each = 20L), nrow = 20L)
  mat2 <- mat1

  # Place zeros ONLY in 2010 (outside timeframe 2011:2015)
  mat1[, 1] <- 0
  mat2[, 1] <- 0
  obj <- make_mock_abund_obj(yrs, list(mat1, mat2), groups = c("REG_1", "REG_2"))

  # Sub-window 2011:2015 has no zeros -> no warning and exact 2.0%/yr slope preserved (no +0.5 shift!)
  expect_no_warning(tr_clean <- ag.trend(obj, timeframe = c(2011, 2015)))
  expect_equal(
    tr_clean$growth$Est[tr_clean$growth$type == "predicted"],
    c(2.0, 2.0),
    tolerance = 1e-10
  )

  # Full window 2010:2015 includes zeros -> single combined warning naming both groups
  expect_warning(
    tr_zero <- ag.trend(obj, timeframe = c(2010, 2015)),
    "REG_1, REG_2"
  )
  expect_true(all(is.finite(tr_zero$growth$Est)))
})

test_that("ag.trend supports keep.fitted.samples = FALSE, stat = 'mean', and multi-column groups", {
  fx <- get_cached_fixture(obl.corr = FALSE)
  site_meta <- dplyr::distinct(fx$data[, c("site", "region", "rca")])

  set.seed(77)
  N <- sample.abund(fx$fit, fx$data, yrs = 2005:2019, size = 60, add.site.data = site_meta)
  multi.N <- ag.abund(N, c("region", "rca"))

  tr_lean <- ag.trend(
    multi.N,
    timeframe = c(2019, 2005), # reversed order sorts automatically
    ci.prob = 0.9,
    stat = "mean",
    keep.fitted.samples = FALSE
  )

  expect_true(all(c("region", "rca", "type", "Est", "lower", "upper") %in% names(tr_lean$growth)))
  expect_true(all(c("region", "rca", "year", "type", "Est", "lower", "upper") %in% names(tr_lean$fitted)))
  expect_false("fitted.pred" %in% names(tr_lean$sample))
  expect_false("fitted.real" %in% names(tr_lean$sample))
  expect_true(all(c("trend.pred", "growth.pred", "trend.real", "growth.real") %in% names(tr_lean$sample)))

  # Input validation checks
  expect_error(ag.trend(multi.N, timeframe = 2015), "timeframe")
  expect_error(ag.trend(multi.N, timeframe = c(2019, 2025)), "At least 2")
  expect_error(ag.trend(multi.N, timeframe = c(2005, 2019), ci.prob = 0), "ci.prob")
})
