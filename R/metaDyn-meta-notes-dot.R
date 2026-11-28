#' Notes on the Fit of a metadynmeta Object
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `metadynmeta`.
#'
#' @return Returns a character vector of notes
#'   (empty when there is nothing to report):
#'   the Stage 2 model did not converge,
#'   it is not admissible,
#'   the parameters may not be estimable from the data,
#'   `tau_sqr` is near singular or has variances near zero,
#'   or some sampling covariance matrices were replaced.
#'
#' @keywords internal
#' @noRd
.MetaNotes <- function(object) {
  notes <- character(length = 0)
  if (isFALSE(x = object$converged)) {
    notes <- c(
      notes,
      paste(
        "The Stage 2 model did not converge",
        "(see `converged()`). Interpret with caution."
      )
    )
  }
  if (isFALSE(x = object$admissible)) {
    notes <- c(
      notes,
      paste(
        "The fit is not admissible: an estimate, a standard error,",
        "or a confidence limit is not finite."
      )
    )
  }
  if (isFALSE(x = object$parameters$estimable)) {
    notes <- c(
      notes,
      paste0(
        "The parameters may not be estimable from the data: ",
        paste(object$parameters$reasons, collapse = "; "),
        "."
      )
    )
  }
  boundary <- object$tau_sqr_boundary
  if (!is.null(x = boundary)) {
    if (isTRUE(x = boundary$near_singular) || any(boundary$near_zero)) {
      near_zero <- names(x = boundary$near_zero)[boundary$near_zero]
      notes <- c(
        notes,
        paste0(
          "`tau_sqr` is at or near the boundary (smallest eigenvalue ",
          format(x = boundary$eigen_min, digits = 3),
          if (length(x = near_zero) > 0L) {
            paste0(
              "; variances near zero: ",
              paste(near_zero, collapse = ", ")
            )
          },
          "). Wald intervals are not valid tests of a zero variance."
        )
      )
    }
  }
  if (any(object$v_adjusted)) {
    notes <- c(
      notes,
      paste0(
        sum(object$v_adjusted),
        " of ",
        length(x = object$v_adjusted),
        " sampling covariance matrices in `v` were not positive definite ",
        "and were replaced using Matrix::nearPD() (see `v_adjusted`)."
      )
    )
  }
  notes
}
