#' Restore the Random Number Generator State
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param seed Output of `.SeedSave()`.
#'
#' @keywords internal
#' @noRd
.SeedRestore <- function(seed) {
  if (is.null(x = seed)) {
    if (
      exists(
        x = ".Random.seed",
        envir = globalenv(),
        inherits = FALSE
      )
    ) {
      rm(
        list = ".Random.seed",
        envir = globalenv()
      )
    }
  } else {
    assign(
      x = ".Random.seed", # nolint: object_name_linter. Reason: base R name.
      value = seed,
      envir = globalenv()
    )
  }
  invisible(x = NULL)
}
