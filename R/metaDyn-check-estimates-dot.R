#' Check the Sampling Covariance Matrices
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details Names the elements of each `y` with `ynames`
#'   and replaces each `v` that is not positive definite,
#'   relative to its own scale
#'   (smallest eigenvalue `<= tol` times the largest absolute eigenvalue),
#'   with the nearest positive definite matrix from [Matrix::nearPD()].
#'
#' @param y List of numeric vectors.
#' @param v List of sampling covariance matrices.
#' @param ynames Character vector.
#'   Names of the elements of each `y`.
#' @param tol Numeric.
#'   Relative eigenvalue tolerance.
#'
#' @return Returns a list with elements
#'   `y`, `v`,
#'   and `adjusted`
#'   (a logical vector, `TRUE` where `v` was replaced).
#'
#' @keywords internal
#' @noRd
.CheckEstimates <- function(y,
                            v,
                            ynames,
                            tol = 1e-8) {
  .NotPD <- function(x) {
    ev <- eigen(
      x = x,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    min(ev) <= tol * max(abs(x = ev))
  }
  adjusted <- vapply(
    X = v,
    FUN = .NotPD,
    FUN.VALUE = logical(length = 1)
  )
  v_names <- names(x = v)
  v <- lapply(
    X = seq_along(along.with = v),
    FUN = function(i) {
      x <- v[[i]]
      if (adjusted[i]) {
        x <- as.matrix(
          x = Matrix::nearPD(x = x)$mat
        )
      }
      colnames(x = x) <- rownames(x = x) <- ynames
      x
    }
  )
  names(x = v) <- v_names
  y <- lapply(
    X = y,
    FUN = function(x) {
      names(x = x) <- ynames
      x
    }
  )
  names(x = adjusted) <- names(x = y)
  list(
    y = y,
    v = v,
    adjusted = adjusted
  )
}
