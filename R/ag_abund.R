#' @title Aggregate abundance samples
#' @description Takes abundance samples created with [sample.abund()] and
#' aggregates them across one or more grouping variables in `x`.
#' @param x A sample abundance data frame produced by [sample.abund()].
#' @param ag.var Character vector of one or more grouping column names in `x`
#' (e.g., `"region"` or `c("region", "rca")`).
#' @author Devin S. Johnson
#' @export
ag.abund <- function(x, ag.var) {
  if (!is.character(ag.var) || length(ag.var) < 1L) {
    stop("`ag.var` must be a character vector of one or more column names in `x`.")
  }
  missing_vars <- setdiff(ag.var, colnames(x))
  if (length(missing_vars) > 0L) {
    stop("Grouping variable(s) not found in `x`: ", paste(missing_vars, collapse = ", "))
  }

  results <- x %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(ag.var))) %>%
    dplyr::summarise(
      surv.times = list({
        u <- unique(unlist(.data$surv.times, use.names = FALSE))
        if (length(u) == 0L) integer(0) else sort(u)
      }),
      N.pred = list(purrr::reduce(.data$N.pred, `+`)),
      N.real = list(purrr::reduce(.data$N.real, `+`)),
      .groups = "drop"
    )

  attr(results, "site.level") <- FALSE
  attr(results, "ag.vars") <- ag.var
  return(results)
}
