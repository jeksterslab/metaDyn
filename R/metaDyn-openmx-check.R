.CheckOpenMx <- function() {
  # OpenMx evaluates algebras such as mxRobustLog() from the search path,
  # so the fitted models need OpenMx attached, not only loaded
  if (!("package:OpenMx" %in% search())) {
    stop(
      paste0(
        "OpenMx must be attached: run `library(metaDyn)` ",
        "(or `library(OpenMx)`) first."
      )
    )
  }
  invisible(TRUE)
}
