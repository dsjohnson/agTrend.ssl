test_that("ag.abund and ag.summary preserve draw sums and exact cross-level mean additivity", {
  fx <- get_cached_fixture(obl.corr = FALSE)
  site_meta <- dplyr::distinct(fx$data[, c("site", "region", "rca")])

  set.seed(321)
  N <- sample.abund(fx$fit, fx$data, yrs = 2010:2019, size = 200, add.site.data = site_meta, keep.par = TRUE)
  reg.N <- ag.abund(N, "region")
  tot.N <- N %>% dplyr::mutate(total = "ALL") %>% ag.abund("total")

  expect_false(attr(reg.N, "site.level"))
  expect_identical(attr(reg.N, "ag.vars"), "region")

  # Draw-by-draw matrix conservation across site -> region -> total
  expect_equal(Reduce(`+`, N$N.pred), Reduce(`+`, reg.N$N.pred))
  expect_equal(Reduce(`+`, reg.N$N.pred), tot.N$N.pred[[1]])
  expect_equal(Reduce(`+`, N$N.real), tot.N$N.real[[1]])

  # stat = "mean" restores exact cross-level additivity in every year
  N.mean   <- ag.summary(N, ci.prob = 0.9, stat = "mean")
  reg.mean <- ag.summary(reg.N, ci.prob = 0.9, stat = "mean")
  tot.mean <- ag.summary(tot.N, ci.prob = 0.9, stat = "mean")

  site_yr_sums <- tapply(N.mean$est.pred, N.mean$year, sum)
  reg_yr_sums  <- tapply(reg.mean$est.pred, reg.mean$year, sum)
  expect_equal(as.numeric(site_yr_sums), tot.mean$est.pred, tolerance = 1e-10)
  expect_equal(as.numeric(reg_yr_sums), tot.mean$est.pred, tolerance = 1e-10)

  # Default stat = "median" runs cleanly (including when keep.par = TRUE) and orders HPD bounds
  reg.med <- ag.summary(reg.N, ci.prob = 0.9)
  expect_true(all(reg.med$ci.pred.lower <= reg.med$ci.pred.upper))
  expect_true(all(reg.med$ci.real.lower <= reg.med$ci.real.upper))

  # In 2016 all REG_B sites (S3 and S4) were surveyed -> realized variance is zero
  reg_b_2016 <- reg.med[reg.med$region == "REG_B" & reg.med$year == 2016L, ]
  expect_equal(reg_b_2016$surveyed, 1)
  expect_equal(reg_b_2016$se.real, 0)
})

test_that("ag.abund and ag.summary support multi-column grouping variables", {
  fx <- get_cached_fixture(obl.corr = FALSE)
  site_meta <- dplyr::distinct(fx$data[, c("site", "region", "rca")])

  set.seed(44)
  N <- sample.abund(fx$fit, fx$data, yrs = 2015:2019, size = 50, add.site.data = site_meta)
  multi.N <- ag.abund(N, c("region", "rca"))
  expect_identical(attr(multi.N, "ag.vars"), c("region", "rca"))
  expect_true(all(c("region", "rca", "surv.times", "N.pred", "N.real") %in% names(multi.N)))

  multi.summ <- ag.summary(multi.N, ci.prob = 0.9)
  expect_identical(names(multi.summ)[1:3], c("region", "rca", "year"))
  expect_identical(nrow(multi.summ), nrow(multi.N) * 5L)

  expect_error(ag.abund(N, character(0)), "ag.var")
  expect_error(ag.abund(N, "nonexistent_col"), "not found")
  expect_error(ag.summary(N, ci.prob = 1.2), "ci.prob")
})
