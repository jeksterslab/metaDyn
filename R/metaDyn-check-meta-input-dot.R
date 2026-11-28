#' Check the Input of the Meta Function
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @details Stops with a clear message if
#'   `y` is not a non-empty list of finite numeric vectors of equal length,
#'   `v` is not a list of the same length
#'   of finite, symmetric `p` by `p` numeric matrices,
#'   or `x` or `z` (when not `NULL`)
#'   are not lists of the same length
#'   with numeric elements of equal length.
#'
#' @inheritParams Meta
#' @param tol Numeric.
#'   Relative tolerance for the symmetry of `v`.
#'
#' @return Returns `p`, the length of each element of `y`, invisibly.
#'
#' @keywords internal
#' @noRd
.CheckMetaInput <- function(y,
                            v,
                            x = NULL,
                            z = NULL,
                            tol = 1e-8) {
  if (!is.list(x = y) || length(x = y) == 0L) {
    stop(
      "`y` must be a non-empty list of numeric vectors.",
      call. = FALSE
    )
  }
  n <- length(x = y)
  y_ok <- vapply(
    X = y,
    FUN = function(i) {
      is.numeric(x = i) && length(x = i) > 0L && all(is.finite(x = i))
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(y_ok)) {
    stop(
      paste0(
        "Each element of `y` must be a numeric vector ",
        "with finite values. Check element(s): ",
        paste(which(x = !y_ok), collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }
  p <- length(x = y[[1]])
  y_len <- vapply(
    X = y,
    FUN = length,
    FUN.VALUE = integer(length = 1)
  )
  if (any(y_len != p)) {
    stop(
      paste0(
        "All elements of `y` must have the same length (",
        p,
        "). Check element(s): ",
        paste(which(x = y_len != p), collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }
  if (!is.list(x = v) || length(x = v) != n) {
    stop(
      paste0(
        "`v` must be a list with the same length as `y` (",
        n,
        ")."
      ),
      call. = FALSE
    )
  }
  v_ok <- vapply(
    X = v,
    FUN = function(i) {
      if (
        !is.numeric(x = i) ||
          !is.matrix(x = i) ||
          !identical(x = dim(x = i), y = c(p, p)) ||
          !all(is.finite(x = i))
      ) {
        FALSE
      } else {
        scale <- max(1, abs(x = i))
        max(abs(x = i - t(x = i))) <= tol * scale
      }
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(v_ok)) {
    stop(
      paste0(
        "Each element of `v` must be a finite, symmetric ",
        p,
        " by ",
        p,
        " numeric matrix. Check element(s): ",
        paste(which(x = !v_ok), collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }
  .CheckList <- function(w,
                         arg) {
    if (!is.null(x = w)) {
      if (!is.list(x = w) || length(x = w) != n) {
        stop(
          paste0(
            "`",
            arg,
            "` must be a list with the same length as `y` (",
            n,
            ")."
          ),
          call. = FALSE
        )
      }
      w_ok <- vapply(
        X = w,
        FUN = function(i) {
          is.numeric(x = i) && length(x = i) > 0L
        },
        FUN.VALUE = logical(length = 1)
      )
      if (!all(w_ok)) {
        stop(
          paste0(
            "Each element of `",
            arg,
            "` must be a numeric vector. Check element(s): ",
            paste(which(x = !w_ok), collapse = ", "),
            "."
          ),
          call. = FALSE
        )
      }
      w_len <- vapply(
        X = w,
        FUN = length,
        FUN.VALUE = integer(length = 1)
      )
      if (any(w_len != w_len[1])) {
        stop(
          paste0(
            "All elements of `",
            arg,
            "` must have the same length (",
            w_len[1],
            "). Check element(s): ",
            paste(which(x = w_len != w_len[1]), collapse = ", "),
            "."
          ),
          call. = FALSE
        )
      }
    }
    invisible(x = NULL)
  }
  .CheckList(
    w = x,
    arg = "x"
  )
  .CheckList(
    w = z,
    arg = "z"
  )
  invisible(x = p)
}
