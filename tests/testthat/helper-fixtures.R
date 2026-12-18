# Shared synthetic data generators and cached GAM fixtures for agTrend.ssl tests

make_mock_allcounts_sheets <- function() {
  list(
    wdpspup = data.frame(
      SITE   = c("ADAK", "AGATTU", "LOW_SITE"),
      REGION = c("C ALEU", "W ALEU", "C ALEU"),
      RCA    = c(4, 1, 4),
      `2015` = c(100, 250, 0),
      `2016` = c(NA_real_, 260, NA_real_),
      `2017` = c(NA, NA, NA),
      `2018` = c(120, NA_real_, 5),
      `2019` = c(130, 280, NA_real_),
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    wdpsnp = data.frame(
      SITE   = c("ADAK", "UGAMAK"),
      REGION = c("C ALEU", "E ALEU"),
      RCA    = c(4, 6),
      `2002` = c(300, 500),
      `2003` = c(NA, NA),
      `2004` = c(310, 520),
      `2008` = c(330, NA_real_),
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    edpspup = data.frame(
      SITE   = c("A\u00d1O NUEVO", "FORRESTER ", "ZERO_SITE"),
      REGION = c("CA", " SE AK", "BC"),
      `2015` = c(140, 3500, 0),
      `2016` = c(NA, NA, NA),
      `2017` = c(160, 3660, 0),
      `2019` = c(NA_real_, 3650, NA_real_),
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    edpsnp = data.frame(
      SITE   = c("A\u00d1O NUEVO", "ST GEORGE"),
      REGION = c("CA", "CA"),
      `2000` = c(400, 600),
      `2015` = c(450, NA_real_),
      `2017` = c(470, 620),
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    edpsnp_corr = data.frame(
      SITE   = c("A\u00d1O NUEVO", "ST GEORGE", "EXTRA JETTY"),
      REGION = c("CA", "CA", "OR"),
      `2000` = c(1, 1, 1),
      `2015` = c(NA_real_, NA_real_, 0),
      `2017` = c(0, NA_real_, NA_real_),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  )
}

get_mock_allcounts_path <- function() {
  bundled <- testthat::test_path("fixtures", "mock_allcounts.xlsx")
  if (file.exists(bundled)) {
    return(bundled)
  }
  testthat::skip_if_not_installed("writexl")
  tmp <- tempfile(pattern = "mock_allcounts_", fileext = ".xlsx")
  writexl::write_xlsx(make_mock_allcounts_sheets(), path = tmp)
  tmp
}

make_sim_ssl_data <- function(seed = 42L) {
  set.seed(seed)
  sites <- data.frame(
    site   = c("S1", "S2", "S3", "S4"),
    region = factor(c("REG_A", "REG_A", "REG_B", "REG_B")),
    rca    = c(1L, 1L, 2L, 2L),
    base   = c(180, 320, 260, 140),
    rate   = c(0.04, 0.035, -0.025, -0.03),
    stringsAsFactors = FALSE
  )
  yrs <- 2000:2019
  grid <- merge(sites, data.frame(year = yrs), by = NULL)
  grid <- grid[order(grid$site, grid$year), ]
  grid$obl <- as.integer(grid$year < 2004L)

  mu <- grid$base * exp(grid$rate * (grid$year - 2000) - 0.03903366 * grid$obl)
  grid$count <- as.numeric(stats::rpois(nrow(grid), lambda = mu))

  # Introduce temporally misaligned missing surveys (including unsurveyed 2018-2019 for S2 & S4)
  drop_pairs <- list(
    S1 = c(2003L, 2011L, 2016L),
    S2 = c(2005L, 2018L, 2019L),
    S3 = c(2002L, 2009L, 2015L),
    S4 = c(2017L, 2018L, 2019L)
  )
  keep <- rep(TRUE, nrow(grid))
  for (st in names(drop_pairs)) {
    keep[grid$site == st & grid$year %in% drop_pairs[[st]]] <- FALSE
  }
  out <- grid[keep, c("site", "region", "rca", "year", "count", "obl")]
  rownames(out) <- NULL

  # Attach n.survey and n.nonzero matching proc.data() output
  counts_by_site <- split(out$count, out$site)
  out$n.survey  <- vapply(out$site, function(s) length(counts_by_site[[s]]), integer(1L))
  out$n.nonzero <- vapply(out$site, function(s) sum(counts_by_site[[s]] > 0), integer(1L))
  dplyr::as_tibble(out)
}

.test_cache <- new.env(parent = emptyenv())

get_cached_fixture <- function(obl.corr = FALSE) {
  key <- if (obl.corr) "obl_true" else "obl_false"
  if (!exists(key, envir = .test_cache, inherits = FALSE)) {
    dat <- make_sim_ssl_data(seed = 42L)
    fit <- fit.gam(
      data = dat,
      obl.corr = obl.corr,
      alt.mod = list(
        mu.form  = count ~ s(year, k = 5) + s(year, site, bs = "fs", k = 5),
        p.form   = ~ s(region, bs = "re"),
        phi.form = ~ s(region, bs = "re")
      )
    )
    assign(key, list(data = dat, fit = fit), envir = .test_cache)
  }
  get(key, envir = .test_cache, inherits = FALSE)
}
