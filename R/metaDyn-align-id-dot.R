#' Align Person-Level Data With the Converged IDs of a varmxid Object
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details If `w` is named,
#'   its elements are matched to the IDs in `names(object$converged)`
#'   (with any `CTVAR_ID` or `DTVAR_ID` prefix removed from both).
#'   Every converged ID must be present in `names(w)`.
#'   If `w` is unnamed,
#'   it must have one element per ID in `object$converged`,
#'   in the same order.
#'
#' @param w Optional list with one element per person
#'   (for example, `x` or `z`).
#' @param object Object of class `varmxid`.
#' @param arg Character string.
#'   Name of the argument, for error messages.
#'
#' @return Returns `w` for the converged IDs, in the order of `y`,
#'   or `NULL` if `w` is `NULL`.
#'
#' @keywords internal
#' @noRd
.AlignID <- function(w,
                     object,
                     arg) {
  if (is.null(x = w)) {
    out <- NULL
  } else {
    converged <- object$converged
    if (!is.list(x = w)) {
      stop(
        paste0(
          "`",
          arg,
          "` must be a list with one element per person."
        ),
        call. = FALSE
      )
    }
    .StripID <- function(id) {
      sub(
        pattern = "^(CTVAR_ID|DTVAR_ID)",
        replacement = "",
        x = id
      )
    }
    ids <- names(x = converged)
    if (!is.null(x = names(x = w)) && !is.null(x = ids)) {
      ids <- .StripID(ids)
      w_ids <- .StripID(names(x = w))
      if (anyDuplicated(x = w_ids) > 0L) {
        stop(
          paste0(
            "The names of `",
            arg,
            "` must be unique."
          ),
          call. = FALSE
        )
      }
      keep <- ids[converged]
      missing_ids <- setdiff(
        x = keep,
        y = w_ids
      )
      if (length(x = missing_ids) > 0L) {
        stop(
          paste0(
            "The names of `",
            arg,
            "` do not include the ID(s): ",
            paste(missing_ids, collapse = ", "),
            "."
          ),
          call. = FALSE
        )
      }
      out <- w[match(x = keep, table = w_ids)]
      names(x = out) <- keep
    } else {
      if (length(x = w) != length(x = converged)) {
        stop(
          paste0(
            "`",
            arg,
            "` has ",
            length(x = w),
            " element(s), but the fitted object has ",
            length(x = converged),
            " ID(s). ",
            "Give one element per ID (in the order of the IDs), ",
            "or name the elements by ID."
          ),
          call. = FALSE
        )
      }
      out <- w[converged]
    }
  }
  out
}
