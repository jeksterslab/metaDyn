#' Boundary Diagnostics for the Heterogeneity Covariance
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param model A fitted OpenMx model from [Meta()].
#' @param eigen_tol Numeric.
#'   `tau_sqr` is near singular
#'   when its smallest eigenvalue is below `eigen_tol`.
#' @param var_tol Numeric.
#'   A variance in `tau_sqr` is near zero
#'   when it is at most `var_tol`.
#'
#' @return Returns `NULL` when the model has no `tau_sqr`
#'   (fixed-effect models).
#'   Otherwise, a list with elements
#'   `eigen_min` (the smallest eigenvalue of `tau_sqr`),
#'   `near_singular` (logical),
#'   and `near_zero` (a named logical vector, one element per variance).
#'
#' @keywords internal
#' @noRd
.MetaBoundary <- function(model,
                          eigen_tol = 1e-8,
                          var_tol = 1e-6) {
  mat_names <- c(
    names(x = model$algebras),
    names(x = model$matrices)
  )
  if ("tau_sqr" %in% mat_names) {
    tau_sqr <- OpenMx::mxEvalByName(
      name = "tau_sqr",
      model = model,
      compute = TRUE
    )
    tau_sqr <- 0.5 * (
      tau_sqr + t(x = tau_sqr)
    )
    eigen_min <- min(
      eigen(
        x = tau_sqr,
        symmetric = TRUE,
        only.values = TRUE
      )$values
    )
    # the names of the effects come from alpha
    ynames <- if ("alpha" %in% mat_names) {
      rownames(
        x = OpenMx::mxEvalByName(
          name = "alpha",
          model = model
        )
      )
    }
    if (length(x = ynames) != nrow(x = tau_sqr)) {
      ynames <- paste0(
        "y",
        seq_len(length.out = nrow(x = tau_sqr))
      )
    }
    near_zero <- stats::setNames(
      object = diag(x = tau_sqr) <= var_tol,
      nm = ynames
    )
    list(
      eigen_min = eigen_min,
      near_singular = eigen_min < eigen_tol,
      near_zero = near_zero
    )
  } else {
    NULL
  }
}
