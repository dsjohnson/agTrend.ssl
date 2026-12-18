################################################################################
### Package imports
################################################################################

#' @importFrom stats coef
#' @importFrom stats median
#' @importFrom stats plogis
#' @importFrom stats predict
#' @importFrom stats rgamma
#' @importFrom stats rpois
#' @importFrom stats sd
#' @importFrom stats setNames
#' @importFrom stats terms
#' @importFrom stats vcov
#' @rawNamespace import(mgcv, except = rmvn)
#' @importFrom mgcv rTweedie
#' @importFrom mvnfast rmvn
#' @importFrom rlang .data
#' @importFrom utils globalVariables
#' @importFrom stringi stri_trans_general
#' @import dplyr purrr tidyr readxl coda

utils::globalVariables(c(
  ".", ".x", "SITE", "site", "year", "count",
  "X", "X.mu", "X.p", "X.phi", "mu", "p", "phi",
  "REGION", "obl", "RCA"
))


################################################################################
### Internal utility functions
################################################################################

# Vectorized compound Poisson-Gamma sampler for Tweedie(mu, p, phi) with 1 < p < 2
draw.tw <- function(mu, p, phi, ...) {
  if (is.null(dim(mu))) {
    mu <- matrix(mu, ncol = 1L)
  }
  nr <- nrow(mu)
  nc <- ncol(mu)

  p_mat <- if (is.matrix(p) && nrow(p) == nr && ncol(p) == nc) {
    p
  } else {
    matrix(as.numeric(p), nrow = nr, ncol = nc)
  }

  phi_mat <- if (is.matrix(phi) && nrow(phi) == nr && ncol(phi) == nc) {
    phi
  } else {
    matrix(as.numeric(phi), nrow = nr, ncol = nc)
  }

  # Guard strictly inside (1, 2) against extreme tail draws
  p_mat <- pmin(pmax(p_mat, 1 + 1e-6), 2 - 1e-6)

  two_minus_p <- 2 - p_mat
  lam <- (mu^two_minus_p) / (phi_mat * two_minus_p)

  n_tot <- nr * nc
  N_pois <- stats::rpois(n_tot, lam)

  out <- numeric(n_tot)
  pos <- which(N_pois > 0L)
  if (length(pos) > 0L) {
    p_pos <- p_mat[pos]
    p_minus_1 <- p_pos - 1
    shape <- N_pois[pos] * (2 - p_pos) / p_minus_1
    scale <- phi_mat[pos] * p_minus_1 * (mu[pos]^p_minus_1)
    out[pos] <- stats::rgamma(length(pos), shape = shape, scale = scale)
  }

  matrix(out, nrow = nr, ncol = nc)
}

get.real <- function(N.pred, data, ...) {
  surv.idx <- which(!is.na(data$count))
  if (length(surv.idx) == 0L) {
    return(N.pred)
  }
  obl.corr <- isTRUE(attr(data, "obl.corr"))
  obs <- if (obl.corr) {
    data$count[surv.idx] * exp(0.03903366 * data$obl[surv.idx])
  } else {
    data$count[surv.idx]
  }
  N.pred[, surv.idx] <- rep(obs, each = nrow(N.pred))
  N.pred
}

not_yr_col <- function(x) {
  suppressWarnings(colnames(x)[which(is.na(as.numeric(colnames(x))))])
}

col_est <- function(mat, stat = "median") {
  mat <- as.matrix(mat)
  if (stat == "mean") {
    unname(colMeans(mat))
  } else {
    unname(apply(mat, 2L, stats::median))
  }
}

col_sd <- function(mat) {
  mat <- as.matrix(mat)
  n <- nrow(mat)
  if (n <= 1L) {
    return(rep(NA_real_, ncol(mat)))
  }
  m <- colMeans(mat)
  centered <- mat - rep(m, each = n)
  unname(sqrt(colSums(centered * centered) / (n - 1L)))
}

hpd_df <- function(mat, prob, col_names = c("lower", "upper")) {
  mat <- as.matrix(mat)
  ci <- coda::HPDinterval(coda::mcmc(mat), prob = prob)
  ci <- as.data.frame(matrix(ci, ncol = 2L))
  colnames(ci) <- col_names
  ci
}
