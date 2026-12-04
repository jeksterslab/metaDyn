#' Convergence Criterion of a Meta-Analysis Fit
#'
#' The test that accepted a fit:
#' the `criterion` attribute of `.MxHelperIsGoodFit()`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param model A fitted OpenMx model from [Meta()].
#' @param converged Logical.
#'   Whether the final fit converged.
#' @param grad_tol Positive number.
#'   Largest absolute gradient of a good fit.
#' @param nd_tol Non-negative number.
#'   Largest Newton decrement of a good fit.
#'
#' @return Returns `"gradient"` or `"newton"`
#'   when `converged` and the fit passes `.MxHelperIsGoodFit()`,
#'   and `NA_character_` otherwise.
#'
#' @keywords internal
#' @noRd
.MetaCriterion <- function(model,
                           converged,
                           grad_tol,
                           nd_tol) {
  criterion <- NULL
  if (isTRUE(x = converged)) {
    criterion <- attr(
      x = .MxHelperIsGoodFit(
        x = model,
        grad_tol = grad_tol,
        ok_codes = 0L,
        require_finite_fit = TRUE,
        nd_tol = nd_tol
      ),
      which = "criterion"
    )
  }
  if (is.null(x = criterion)) {
    criterion <- NA_character_
  }
  criterion
}
