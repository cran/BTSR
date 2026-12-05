#' @title Dominguez and Lobato Test for Martingale Difference Hypothesis
#'
#' @description
#' Performs the Dominguez and Lobato (2003) test for the martingale difference hypothesis.
#'
#' @param y A numeric vector.
#' @param B The number of bootstrap iterations. Default is 300.
#' @param p The maximum number of lags to be considered. Default is 1.
#'
#' @details
#' The null hypothesis is that the series `y` is a martingale difference sequence.
#' Rejecting the null hypothesis suggests the presence of serial correlation.
#' The function returns both the Cramer-von Mises (Cp) and Kolmogorov-Smirnov (Kp)
#' test statistics, along with their corresponding p-values obtained via wild bootstrap.
#'
#' @return
#' A list with the following components:
#' \item{Cp}{The Cramer-von Mises test statistic.}
#' \item{Kp}{The Kolmogorov-Smirnov test statistic.}
#' \item{Cp.pval}{The wild bootstrap p-value for the Cp test.}
#' \item{Kp.pval}{The wild bootstrap p-value for the Kp test.}
#'
#' @references
#' \insertRef{dominguez2003}{BTSR}
#'
#' \insertRef{charles2011}{BTSR}
#'
#' @export
#' @examples
#' r <- rnorm(50)
#' dl.test(r, B = 100)
#'
dl.test <- function(y, B = 300, p = 1) {
  # Input arguments validation
  if (!is.numeric(y)) .stop.with.message(" 'y' must be a numeric vector.")
  if (any(is.na(y))) .stop.with.message(" 'y' must not contain NA values.")

  if (B <= 0) .stop.with.message(" 'B' must be a positive integer.")
  if (p <= 0) .stop.with.message(" 'p' must be a positive integer.")
  if (p >= length(y)) .stop.with.message(" 'p' must be smaller than length(y).")

  # Call to the Fortran subroutine
  # The Fortran subroutine is expected to return 4 values:
  # 1. Cp statistic
  # 2. Kp statistic
  # 3. Cp p-value
  # 4. Kp p-value
  out <- .Fortran("dltest",
    n = as.integer(length(y)),
    y = as.double(y),
    B = as.integer(B),
    p = as.integer(p),
    vals = numeric(4)
  )

  # Format the output as a list
  list(
    Cp = out$vals[1],
    Kp = out$vals[2],
    Cp.pval = out$vals[3],
    Kp.pval = out$vals[4]
  )
}
