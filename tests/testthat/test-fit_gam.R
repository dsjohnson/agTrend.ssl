test_that("fit.gam fits default and custom models and records obl.corr attribute", {
  fx <- get_cached_fixture(obl.corr = FALSE)
  expect_s3_class(fx$fit, "gam")
  expect_false(attr(fx$fit, "obl.corr"))

  fx_obl <- get_cached_fixture(obl.corr = TRUE)
  expect_s3_class(fx_obl$fit, "gam")
  expect_true(attr(fx_obl$fit, "obl.corr"))

  # Default model (alt.mod = NULL) also converges when n_obs > n_coefs
  fit_def <- fit.gam(data = fx$data, obl.corr = FALSE)
  expect_s3_class(fit_def, "gam")
  expect_false(attr(fit_def, "obl.corr"))
})

test_that("fit.gam accepts shorthand alt.mod names and character grouping covariates", {
  dat_chr <- make_sim_ssl_data(seed = 42L)
  dat_chr$region <- as.character(dat_chr$region)

  # Shorthand 'mu', 'p', 'phi' names + character 'region' auto-coerced to factor
  fit_short <- fit.gam(
    data = dat_chr,
    obl.corr = FALSE,
    alt.mod = list(
      mu  = count ~ s(year, k = 5) + s(year, site, bs = "fs", k = 5),
      p   = ~ region,
      phi = ~ region
    )
  )
  expect_s3_class(fit_short, "gam")

  # Parametric factor terms in p and phi work end-to-end in sample.abund via lpi indices
  set.seed(11)
  N_param <- sample.abund(fit_short, dat_chr, yrs = 2015:2019, size = 30)
  expect_identical(nrow(N_param), 4L)
  expect_identical(dim(N_param$N.pred[[1]]), c(30L, 5L))
})

test_that("fit.gam validates alt.mod names and obl column requirements", {
  dat <- make_sim_ssl_data(seed = 42L)

  expect_error(
    fit.gam(dat, obl.corr = FALSE, alt.mod = list(count ~ s(year, k = 5))),
    "named list"
  )
  expect_error(
    fit.gam(dat, obl.corr = FALSE, alt.mod = list(bad.form = ~ 1)),
    "Unrecognized"
  )

  dat_no_obl <- dplyr::select(dat, -"obl")
  expect_error(
    fit.gam(dat_no_obl, obl.corr = TRUE),
    "obl"
  )

  dat_na_obl <- dat
  dat_na_obl$obl[1] <- NA_integer_
  expect_error(
    fit.gam(dat_na_obl, obl.corr = TRUE),
    "NA"
  )
})
