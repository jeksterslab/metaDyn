#' Save the Random Number Generator State
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details Returns the current `.Random.seed`
#'   (or `NULL` if the generator has not been used),
#'   to be restored with `.SeedRestore()` on exit,
#'   so that a function that calls `set.seed()`
#'   leaves the random number state of the user unchanged.
#'
#' @keywords internal
#' @noRd
.SeedSave <- function() {
  if (
    exists(
      x = ".Random.seed",
      envir = globalenv(),
      inherits = FALSE
    )
  ) {
    get(
      x = ".Random.seed",
      envir = globalenv(),
      inherits = FALSE
    )
  } else {
    NULL
  }
}
