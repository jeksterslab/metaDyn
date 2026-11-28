#' Check Whether a Fit Is Admissible
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details A fit is admissible
#'   when every free parameter estimate,
#'   and every estimate, standard error, and confidence limit
#'   in the Wald table of [summary.metadynmeta()],
#'   is finite.
#'   The check does not depend on convergence:
#'   with [converged()],
#'   a fit is converged and admissible,
#'   converged and inadmissible,
#'   or not converged.
#'
#' @param object Object of class `metadynmeta`.
#'
#' @return Returns a logical value.
#'
#' @keywords internal
#' @noRd
.MetaAdmissible <- function(object) {
  pars <- stats::coef(object = object$output)
  if (!all(is.finite(x = pars))) {
    out <- FALSE
  } else {
    ci <- tryCatch(
      expr = suppressWarnings(
        expr = summary.metadynmeta(
          object = object,
          ci_type = "wald"
        )
      ),
      error = function(e) {
        NULL
      }
    )
    if (is.null(x = ci)) {
      out <- FALSE
    } else {
      ci <- unclass(x = ci)
      cols <- c(
        "est",
        "se",
        grep(
          pattern = "%$",
          x = colnames(x = ci),
          value = TRUE
        )
      )
      out <- all(is.finite(x = ci[, cols, drop = FALSE]))
    }
  }
  out
}
