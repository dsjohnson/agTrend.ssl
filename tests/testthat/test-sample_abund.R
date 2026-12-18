test_that("sample.abund returns expected structure, auto-promoted covariates, and realized counts", {
  fx <- get_cached_fixture(obl.corr = TRUE)
  site_meta <- dplyr::distinct(fx$data[, c("site", "region", "rca")])

  set.seed(99)
  N <- sample.abund(
    fit = fx$fit,
    data = fx$data,
    yrs = 2000:2019,
    size = 80,
    add.site.data = site_meta,
    keep.par = TRUE
  )

  expect_true(isTRUE(attr(N, "site.level")))
  expect_identical(nrow(N), 4L)
  expect_true(all(c("site", "data", "surv.times", "mu", "p", "phi", "N.pred", "N.real", "region", "rca") %in% names(N)))
  expect_identical(dim(N$N.pred[[1]]), c(80L, 20L))
  expect_identical(colnames(N$N.pred[[1]]), as.character(2000:2019))

  # Verify N.real equals oblique-adjusted observed counts in surveyed years and N.pred in missing years
  s2_idx <- which(N$site == "S2")
  s2_obs_2002 <- fx$data$count[fx$data$site == "S2" & fx$data$year == 2002L]
  expect_equal(N$N.real[[s2_idx]][, "2002"], rep(s2_obs_2002 * exp(0.03903366), 80L))

  s2_obs_2010 <- fx$data$count[fx$data$site == "S2" & fx$data$year == 2010L]
  expect_equal(N$N.real[[s2_idx]][, "2010"], rep(s2_obs_2010, 80L))

  # S2 was not surveyed in 2019 -> N.real must equal N.pred
  expect_identical(N$N.real[[s2_idx]][, "2019"], N$N.pred[[s2_idx]][, "2019"])
})

test_that("sample.abund handles zero-survey sub-windows and single-year simulation", {
  fx <- get_cached_fixture(obl.corr = FALSE)

  # In 2018:2019, sites S2 and S4 have zero surveys; region is auto-promoted without add.site.data
  set.seed(55)
  N_sub <- sample.abund(fx$fit, fx$data, yrs = 2018:2019, size = 40)
  expect_true("region" %in% names(N_sub))
  s2_idx <- which(N_sub$site == "S2")
  expect_length(N_sub$surv.times[[s2_idx]], 0L)
  expect_identical(N_sub$N.real[[s2_idx]], N_sub$N.pred[[s2_idx]])

  # Single-year simulation preserves (size x 1) matrix dimensions and column name
  N_one <- sample.abund(fx$fit, fx$data, yrs = 2019L, size = 25)
  expect_identical(dim(N_one$N.pred[[1]]), c(25L, 1L))
  expect_identical(colnames(N_one$N.pred[[1]]), "2019")
})

test_that("sample.abund guards against duplicate data rows and malformed add.site.data", {
  fx <- get_cached_fixture(obl.corr = FALSE)

  dup_data <- dplyr::bind_rows(fx$data, fx$data[1, ])
  expect_error(sample.abund(fx$fit, dup_data, size = 10), "Duplicate")

  bad_meta_no_site <- data.frame(region = c("REG_A", "REG_B"))
  expect_error(
    sample.abund(fx$fit, fx$data, size = 10, add.site.data = bad_meta_no_site),
    "site"
  )

  conflicting_meta <- data.frame(
    site = c("S1", "S1", "S2", "S3", "S4"),
    rca  = c(1L, 99L, 1L, 2L, 2L),
    stringsAsFactors = FALSE
  )
  expect_error(
    sample.abund(fx$fit, fx$data, size = 10, add.site.data = conflicting_meta),
    "conflicting"
  )
})
