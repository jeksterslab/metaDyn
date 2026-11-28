#' Drop IDs From a varmxid Object
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `varmxid`.
#' @param drop Optional vector of unique IDs to drop.
#'
#' @return Returns `object` with selected entries in `object$converged`
#'   set to `FALSE`.
#'
#' @keywords internal
#' @noRd
.DropID <- function(object,
                    drop = NULL) {
  if (!is.null(x = drop) && length(x = drop) >= 1L) {
    if (is.null(x = object$converged)) {
      stop(
        paste(
          "`object$converged`",
          "is required when `drop` is not NULL."
        ),
        call. = FALSE
      )
    }
    if (is.null(x = names(x = object$converged))) {
      stop(
        paste(
          "`object$converged`",
          "must be a named logical vector when `drop` is not NULL."
        ),
        call. = FALSE
      )
    }
    if (!is.logical(x = object$converged)) {
      stop(
        "`object$converged` must be logical.",
        call. = FALSE
      )
    }

    drop <- unique(x = as.character(x = drop))
    id_names <- names(x = object$converged)
    id_unique <- sub(
      pattern = "^(CTVAR_ID|DTVAR_ID)",
      replacement = "",
      x = id_names
    )

    drop_id <- id_names %in% drop | id_unique %in% drop

    if (!any(drop_id)) {
      warning(
        "No entries in `drop` matched names in `object$converged`.",
        call. = FALSE
      )
    } else {
      object$converged[drop_id] <- FALSE
    }
  }
  object
}
