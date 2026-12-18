test_that("draw.tw matches theoretical Tweedie moments and handles edge dimensions", {
  set.seed(101)
  n_draws <- 30000L
  mu_val  <- 80
  p_val   <- 1.4
  phi_val <- 2.0

  mu_mat <- matrix(mu_val, nrow = n_draws, ncol = 2L)
  p_vec  <- rep(p_val, n_draws)
  phi_vec <- rep(phi_val, n_draws)

  draws <- agTrend.ssl:::draw.tw(mu = mu_mat, p = p_vec, phi = phi_vec)
  expect_true(is.matrix(draws))
  expect_identical(dim(draws), c(n_draws, 2L))
  expect_true(all(draws >= 0))

  # Mean = mu, Var = phi * mu^p
  target_var <- phi_val * (mu_val^p_val)
  expect_equal(mean(draws[, 1]), mu_val, tolerance = 0.03)
  expect_equal(stats::var(draws[, 1]), target_var, tolerance = 0.06)

  # Point mass at zero: P(Y = 0) = exp(-lambda)
  mu_small  <- matrix(3.0, nrow = n_draws, ncol = 1L)
  p_small   <- rep(1.5, n_draws)
  phi_small <- rep(2.5, n_draws)
  lam_small <- (3.0^(2 - 1.5)) / (2.5 * (2 - 1.5))
  draws_z   <- agTrend.ssl:::draw.tw(mu = mu_small, p = p_small, phi = phi_small)
  expect_identical(dim(draws_z), c(n_draws, 1L))
  expect_equal(mean(draws_z == 0), exp(-lam_small), tolerance = 0.03)

  # Vector mu (single year without matrix dims) still returns size x 1 matrix
  draws_vec <- agTrend.ssl:::draw.tw(mu = rep(25, 15L), p = rep(1.3, 15L), phi = rep(1.5, 15L))
  expect_identical(dim(draws_vec), c(15L, 1L))
})

test_that("get.real handles zero surveys and oblique photo adjustments cleanly", {
  N_pred <- matrix(seq_len(12), nrow = 3L, ncol = 4L)

  # Zero surveys in window (all count == NA) should return N.pred untouched
  df_none <- data.frame(year = 2016:2019, count = rep(NA_real_, 4L), obl = c(1, 1, 0, 0))
  attr(df_none, "obl.corr") <- TRUE
  expect_identical(agTrend.ssl:::get.real(N_pred, df_none), N_pred)

  # Surveyed years without oblique correction
  df_surv <- data.frame(year = 2016:2019, count = c(100, NA, 200, NA), obl = c(1, 0, 0, 0))
  attr(df_surv, "obl.corr") <- FALSE
  res_no_obl <- agTrend.ssl:::get.real(N_pred, df_surv)
  expect_equal(res_no_obl[, 1], rep(100, 3L))
  expect_equal(res_no_obl[, 2], N_pred[, 2])
  expect_equal(res_no_obl[, 3], rep(200, 3L))

  # Surveyed years with oblique correction: count * exp(0.03903366 * obl)
  attr(df_surv, "obl.corr") <- TRUE
  res_obl <- agTrend.ssl:::get.real(N_pred, df_surv)
  expect_equal(res_obl[, 1], rep(100 * exp(0.03903366), 3L))
  expect_equal(res_obl[, 3], rep(200, 3L))
})

test_that("summary helpers match base stats and coda outputs", {
  set.seed(202)
  m <- matrix(stats::rlnorm(500, meanlog = 3, sdlog = 0.4), nrow = 100L, ncol = 5L)

  expect_equal(agTrend.ssl:::col_est(m, "median"), apply(m, 2L, stats::median))
  expect_equal(agTrend.ssl:::col_est(m, "mean"), colMeans(m))
  expect_equal(agTrend.ssl:::col_sd(m), apply(m, 2L, stats::sd))
  expect_equal(agTrend.ssl:::col_sd(m[1, , drop = FALSE]), rep(NA_real_, 5L))

  ci <- agTrend.ssl:::hpd_df(m, prob = 0.9, col_names = c("lo", "hi"))
  expect_s3_class(ci, "data.frame")
  expect_named(ci, c("lo", "hi"))
  expect_identical(nrow(ci), 5L)
  expect_true(all(ci$lo <= ci$hi))
})
