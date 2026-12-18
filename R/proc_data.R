#' @title Process SSL count data .xlsx file
#' @description The current 'ALLCOUNTS_v(x).xlsx' file is processed into the
#' separate, R-friendly data sets necessary for trend analysis.
#' @param allcounts The file path of the current ALLCOUNTS Excel file.
#' @param age Age class needed; must be one of `'pup'` or `'nonpup'`.
#' @param dps Distinct population segment needed; must be one of `'wdps'` or `'edps'`.
#' @author Devin S. Johnson
#' @export
proc.data <- function(allcounts, age, dps) {
  age <- match.arg(tolower(age), c("pup", "nonpup"))
  dps <- match.arg(tolower(dps), c("wdps", "edps"))

  read_and_pivot <- function(sheet, val_name = "count") {
    df <- readxl::read_excel(allcounts, sheet = sheet)
    not_yr <- not_yr_col(df)
    df <- df %>%
      tidyr::pivot_longer(
        cols = -dplyr::all_of(not_yr),
        names_to = "year",
        values_to = val_name,
        names_transform = list(year = as.integer),
        values_transform = stats::setNames(list(as.numeric), val_name)
      )
    if ("SITE" %in% colnames(df)) {
      df$SITE <- trimws(stringi::stri_trans_general(as.character(df$SITE), "latin-ascii"))
    }
    if ("REGION" %in% colnames(df)) {
      df$REGION <- trimws(stringi::stri_trans_general(as.character(df$REGION), "latin-ascii"))
    }
    dplyr::arrange(df, .data$SITE, .data$year)
  }

  if (dps == "edps") {
    if (age == "pup") {
      out <- read_and_pivot("edpspup", "count")
    } else {
      edps.photo <- read_and_pivot("edpsnp_corr", "obl")
      edpsnp <- read_and_pivot("edpsnp", "count")
      join_cols <- intersect(
        c("SITE", "REGION", "year"),
        intersect(colnames(edpsnp), colnames(edps.photo))
      )
      out <- dplyr::full_join(edpsnp, edps.photo, by = join_cols) %>%
        dplyr::mutate(obl = ifelse(is.na(.data$obl), 0, .data$obl)) %>%
        dplyr::arrange(.data$SITE, .data$year)
    }
  } else {
    if (age == "pup") {
      out <- read_and_pivot("wdpspup", "count")
    } else {
      out <- read_and_pivot("wdpsnp", "count") %>%
        dplyr::mutate(obl = as.integer(.data$year < 2004L))
    }
  }

  colnames(out) <- tolower(colnames(out))
  out <- droplevels(out)
  out <- out[!is.na(out$count), ]

  site.sum <- out %>%
    dplyr::group_by(.data$site) %>%
    dplyr::summarize(
      n.survey = dplyr::n(),
      n.nonzero = sum(.data$count > 0),
      .groups = "drop"
    )

  out <- dplyr::left_join(out, site.sum, by = "site")
  return(out)
}
