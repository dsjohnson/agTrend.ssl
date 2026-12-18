test_that("proc.data handles case-insensitive dps/age, ASCII normalization, and all-NA columns", {
  xlsx <- get_mock_allcounts_path()

  # Uppercase 'eDPS' must read edps sheets (regression test for old `dsp <- tolower(dps)` typo)
  edps_pup <- proc.data(allcounts = xlsx, age = "PUP", dps = "eDPS")
  expect_true(all(c("site", "region", "year", "count", "n.survey", "n.nonzero") %in% names(edps_pup)))
  expect_type(edps_pup$year, "integer")
  expect_type(edps_pup$count, "double")
  expect_false(anyNA(edps_pup$count))

  # Accented characters transliterated and whitespace trimmed
  expect_true("ANO NUEVO" %in% edps_pup$site)
  expect_true("FORRESTER" %in% edps_pup$site)
  expect_true("SE AK" %in% edps_pup$region)

  # Survey summary counts computed accurately
  zero_row <- edps_pup[edps_pup$site == "ZERO_SITE", ]
  expect_equal(unique(zero_row$n.survey), 2L)
  expect_equal(unique(zero_row$n.nonzero), 0L)

  # wDPS pup with all-NA 2017 column
  wdps_pup <- proc.data(allcounts = xlsx, age = "pup", dps = "wdps")
  expect_false(2017L %in% wdps_pup$year)
  low_row <- wdps_pup[wdps_pup$site == "LOW_SITE", ]
  expect_equal(unique(low_row$n.survey), 2L)
  expect_equal(unique(low_row$n.nonzero), 1L)
})

test_that("proc.data assigns oblique indicators properly for wdps and edps non-pups", {
  xlsx <- get_mock_allcounts_path()

  # wDPS non-pups: obl = 1 before 2004, 0 for 2004+
  wdps_np <- proc.data(allcounts = xlsx, age = "nonpup", dps = "WDPS")
  expect_true("obl" %in% names(wdps_np))
  expect_true(all(wdps_np$obl[wdps_np$year < 2004L] == 1L))
  expect_true(all(wdps_np$obl[wdps_np$year >= 2004L] == 0L))

  # eDPS non-pups: full_join with edpsnp_corr fills missing obl with 0 and drops extra corr-only sites
  edps_np <- proc.data(allcounts = xlsx, age = "nonpup", dps = "edps")
  expect_false("EXTRA JETTY" %in% edps_np$site)
  expect_false(anyNA(edps_np$obl))
  ano_2015 <- edps_np[edps_np$site == "ANO NUEVO" & edps_np$year == 2015L, ]
  expect_equal(ano_2015$obl, 0)
  ano_2000 <- edps_np[edps_np$site == "ANO NUEVO" & edps_np$year == 2000L, ]
  expect_equal(ano_2000$obl, 1)
})

test_that("proc.data rejects invalid age or dps arguments", {
  xlsx <- get_mock_allcounts_path()
  expect_error(proc.data(xlsx, age = "pups", dps = "wdps"), "arg")
  expect_error(proc.data(xlsx, age = "pup", dps = "cdps"), "arg")
})
