#' Check Whether the Data Can Support the Free Parameters
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details Warns, naming the numbers, when
#'   the number of free parameters `k`
#'   exceeds the number of observed values `n * d`
#'   (`d`: the elements of `y_i`, plus `z_i`,
#'   plus `x_i` when `fixed_x = FALSE`),
#'   or when a random-effects model has `n <= p + m` units
#'   (too few to estimate the between-unit covariance).
#'
#' @param k Integer.
#'   Number of free parameters.
#' @param n Integer.
#'   Number of meta-analytic units.
#' @param p Integer.
#'   Number of elements of `y_i`.
#' @param m Integer or `NULL`.
#'   Number of covariates.
#' @param r Integer or `NULL`.
#'   Number of distal outcomes.
#' @inheritParams Meta
#'
#' @return Returns a list with elements
#'   `k`, `n`, `d`, `estimable` (logical),
#'   and `reasons` (character vector), invisibly.
#'
#' @keywords internal
#' @noRd
.MetaCheckEstimable <- function(k,
                                n,
                                p,
                                m,
                                r,
                                random,
                                fixed_x) {
  m <- if (is.null(x = m)) {
    0L
  } else {
    m
  }
  r <- if (is.null(x = r)) {
    0L
  } else {
    r
  }
  d <- p + r + if (fixed_x) {
    0L
  } else {
    m
  }
  reasons <- character(length = 0)
  if (k > n * d) {
    reasons <- c(
      reasons,
      paste0(
        "the model has ",
        k,
        " free parameters but only ",
        n * d,
        " observed values (",
        n,
        " units times ",
        d,
        " values each)"
      )
    )
  }
  if (random && n <= p + m) {
    reasons <- c(
      reasons,
      paste0(
        "the between-unit covariance needs more than ",
        p + m,
        " units (",
        p,
        " estimates plus ",
        m,
        " covariates per unit) but there are ",
        n
      )
    )
  }
  if (length(x = reasons) > 0L) {
    warning(
      paste0(
        "The parameters may not be estimable from the data: ",
        paste(reasons, collapse = "; "),
        "."
      ),
      call. = FALSE
    )
  }
  invisible(
    x = list(
      k = k,
      n = n,
      d = d,
      estimable = length(x = reasons) == 0L,
      reasons = reasons
    )
  )
}
