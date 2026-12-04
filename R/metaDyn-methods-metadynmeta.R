#' Summary Method for Object of Class `metadynmeta`
#'
#' @author Ivan Jacob Agaloos Pesigan
#' @param object an object of class `metadynmeta`.
#' @param alpha Numeric vector.
#'   Significance level \eqn{\alpha}.
#'   If `NULL`, the function will check `object`
#'   for `alpha` used in model fitting.
#' @param ci_type Character string.
#'   Valid values are `"wald"` and `"mc"`.
#' @param nrep Positive integer.
#'   Number of replications for `ci_type = "mc"`.
#' @param seed Random seed for `ci_type = "mc"`.
#' @param ncores Positive integer.
#'   Number of cores to use for `ci_type = "mc"`.
#' @param digits Integer indicating the number of decimal places to display.
#' @param robust Logical.
#'   If `TRUE`, use robust (sandwich) sampling variance-covariance matrix.
#'   If `FALSE`, use normal theory sampling variance-covariance matrix.
#'   If `NULL`, the function will check `object`
#'   if robust standard errors are available.
#' @param ... further arguments.
#'
#' @return Returns a matrix of
#'   estimates,
#'   standard errors,
#'   test statistics,
#'   degrees of freedom,
#'   p-values,
#'   and
#'   confidence intervals.
#'
#' @method summary metadynmeta
#' @keywords methods
#' @export
summary.metadynmeta <- function(object,
                                alpha = NULL,
                                ci_type = "wald",
                                robust = NULL,
                                nrep = 1000L,
                                seed = NULL,
                                ncores = NULL,
                                digits = 4,
                                ...) {
  .CheckOpenMx()
  code <- .CheckStatusCode(
    model = object$output
  )
  stopifnot(
    ci_type %in% c("wald", "mc")
  )
  if (is.null(x = alpha)) {
    alpha <- object$args$alpha
  }
  if (is.null(x = robust)) {
    if (is.null(x = object$robust)) {
      robust <- FALSE
    } else {
      robust <- TRUE
    }
  }
  if (robust) {
    if (is.null(x = object$robust)) {
      utils::capture.output(
        suppressMessages(
          expr = suppressWarnings(
            expr = sandwich <- OpenMx::imxRobustSE(
              model = object$output,
              details = TRUE
            )
          )
        )
      )
    } else {
      sandwich <- object$robust
    }
    object$output@output$vcov <- sandwich$cov
    object$output@output$standardErrors <- sandwich$SE
    type <- "robust"
  } else {
    type <- "normal"
  }
  ci <- switch(EXPR = ci_type,
    wald = .CIWaldMeta(
      object = object,
      alpha = alpha
    ),
    mc = .CIMCMeta(
      object = object,
      alpha = alpha,
      nrep = nrep,
      seed = seed,
      ncores = ncores
    )
  )
  print_summary <- round(
    x = ci,
    digits = digits
  )
  class(x = ci) <- c(
    "summary.metadynmeta",
    class(x = ci)
  )
  attr(x = ci, which = "fit") <- object
  attr(x = ci, which = "alpha") <- alpha
  attr(x = ci, which = "digits") <- digits
  attr(x = ci, which = "type") <- type
  attr(x = ci, which = "ci_type") <- ci_type
  attr(x = ci, which = "nrep") <- nrep
  attr(x = ci, which = "seed") <- seed
  attr(x = ci, which = "code") <- code
  attr(x = ci, which = "print_summary") <- print_summary
  ci
}

#' @noRd
#' @keywords internal
#' @exportS3Method print summary.metadynmeta
print.summary.metadynmeta <- function(x,
                                      ...) {
  print_summary <- attr(
    x = x,
    which = "print_summary"
  )
  object <- attr(
    x = x,
    which = "fit"
  )
  type <- attr(
    x = x,
    which = "type"
  )
  ci_type <- attr(
    x = x,
    which = "ci_type"
  )
  code <- attr(
    x = x,
    which = "code"
  )
  cat("Call:\n")
  base::print(x = object$call)
  cat(
    paste0(
      "\n",
      "Status code:\n",
      code,
      "\n"
    )
  )
  if (ci_type == "wald") {
    cat(
      paste0(
        "\n",
        "Confidence intervals type:\n",
        "Wald",
        "\n"
      )
    )
  }
  if (ci_type == "mc") {
    cat(
      paste0(
        "\n",
        "Confidence intervals type:\n",
        "Monte Carlo",
        "\n"
      )
    )
  }
  if (type == "normal") {
    cat(
      paste0(
        "\n",
        "Sampling covariance matrix type:\n",
        "Normal",
        "\n\n"
      )
    )
  }
  if (type == "robust") {
    cat(
      paste0(
        "\n",
        "Sampling covariance matrix type:\n",
        "Sandwich",
        "\n\n"
      )
    )
  }
  print(x = print_summary)
  notes <- .MetaNotes(object = object)
  if (length(x = notes) > 0L) {
    cat(
      paste0(
        "\n",
        "Note: ",
        notes,
        collapse = ""
      ),
      "\n"
    )
  }
  invisible(x = x)
}

#' Print Method for Object of Class `metadynmeta`
#'
#' @author Ivan Jacob Agaloos Pesigan
#' @param x an object of class `metadynmeta`.
#' @inheritParams summary.metadynmeta
#'
#' @inherit summary.metadynmeta return
#'
#' @method print metadynmeta
#' @keywords methods
#' @export
print.metadynmeta <- function(x,
                              alpha = NULL,
                              ci_type = "wald",
                              robust = NULL,
                              nrep = 1000L,
                              seed = NULL,
                              ncores = NULL,
                              digits = 4,
                              ...) {
  stopifnot(
    ci_type %in% c("wald", "mc")
  )
  print.summary.metadynmeta(
    summary.metadynmeta(
      object = x,
      alpha = alpha,
      ci_type = ci_type,
      robust = robust,
      nrep = nrep,
      seed = seed,
      ncores = ncores,
      digits = digits
    )
  )
  invisible(x = x)
}

#' Estimated Parameter Method for an Object of Class
#' `metadynmeta`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @return Returns a vector of estimated parameters.
#'
#' @inheritParams summary.metadynmeta
#'
#' @method coef metadynmeta
#' @keywords methods
#' @export
coef.metadynmeta <- function(object,
                             ...) {
  stats::coef(object = object$output)
}

#' Variance-Covariance Matrix Method for an Object of Class
#' `metadynmeta`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @return Returns the sampling variance-covariance matrix
#'   of the estimated parameters.
#'
#' @inheritParams summary.metadynmeta
#'
#' @method vcov metadynmeta
#' @keywords methods
#' @export
vcov.metadynmeta <- function(object,
                             robust = NULL,
                             ...) {
  if (is.null(x = robust)) {
    if (is.null(x = object$robust)) {
      robust <- FALSE
    } else {
      robust <- TRUE
    }
  }
  if (robust) {
    if (is.null(x = object$robust)) {
      utils::capture.output(
        suppressMessages(
          expr = suppressWarnings(
            expr = sandwich <- OpenMx::imxRobustSE(
              model = object$output,
              details = TRUE
            )
          )
        )
      )
    } else {
      sandwich <- object$robust
    }
    object$output@output$vcov <- sandwich$cov
    object$output@output$standardErrors <- sandwich$SE
  }
  vcov(object$output)
}

#' Confidence Intervals for the Parameter Estimates
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inheritParams summary.metadynmeta
#' @param parm a specification of which parameters
#'   are to be given confidence intervals,
#'   either a vector of numbers or a vector of names.
#'   If missing, all parameters are considered.
#' @param level the confidence level required.
#' @return Returns a matrix of confidence intervals.
#'
#' @method confint metadynmeta
#' @keywords methods
#' @export
confint.metadynmeta <- function(object,
                                parm = NULL,
                                level = 0.95,
                                ci_type = "wald",
                                robust = NULL,
                                nrep = 1000L,
                                seed = NULL,
                                ncores = NULL,
                                ...) {
  .CheckOpenMx()
  stopifnot(
    length(x = level) == 1
  )
  stopifnot(
    ci_type %in% c("wald", "mc")
  )
  if (is.null(x = robust)) {
    if (is.null(x = object$robust)) {
      robust <- FALSE
    } else {
      robust <- TRUE
    }
  }
  if (robust) {
    if (is.null(x = object$robust)) {
      utils::capture.output(
        suppressMessages(
          expr = suppressWarnings(
            expr = sandwich <- OpenMx::imxRobustSE(
              model = object$output,
              details = TRUE
            )
          )
        )
      )
    } else {
      sandwich <- object$robust
    }
    object$output@output$vcov <- sandwich$cov
    object$output@output$standardErrors <- sandwich$SE
  }
  ci <- switch(
    EXPR = ci_type,
    wald = .CIWaldMeta(
      object = object,
      alpha = 1 - level
    ),
    mc = .CIMCMeta(
      object = object,
      alpha = 1 - level,
      nrep = nrep,
      seed = seed,
      ncores = ncores
    )
  )
  ci <- ci[
    ,
    paste0(
      .ProbsofAlpha(alpha = 1 - level) * 100,
      "%"
    ),
    drop = FALSE
  ]
  if (is.null(x = parm)) {
    parameters <- rownames(
      x = ci
    )
    if (!is.null(x = parameters)) {
      parm <- parameters
    } else {
      parm <- seq_len(length.out = dim(x = ci)[1])
    }
  }
  ci <- ci[parm, , drop = FALSE]
  varnames <- colnames(x = ci)
  varnames <- gsub(
    pattern = "%",
    replacement = " %",
    x = varnames
  )
  colnames(x = ci) <- varnames
  ci
}

#' Extract Generic Function
#'
#' A generic function for extracting elements from objects.
#'
#' @param object An object.
#' @param what Character string.
#' @return A value determined by the specific method for the object's class.
#' @keywords methods
#' @export
extract <- function(object,
                    what) {
  UseMethod(generic = "extract")
}

#' Extract Method for an Object of Class
#' `metadynmeta`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @return Returns a list of estimates.
#'
#' @inheritParams summary.metadynmeta
#' @param what Character string.
#'   What specific matrix to extract:
#'   one of
#'   `"alpha"`, `"beta"`, `"gamma"`, `"mu_x"`, `"sigma_x"`,
#'   `"kappa"`, `"phi"`, `"omega"`, `"psi"`, `"tau_sqr"`, or `"i_sqr"`.
#'   Matrices not in the model are `NULL`.
#'   If `what = NULL`,
#'   extract all matrices.
#'
#' @keywords methods
#' @export
#' @method extract metadynmeta
extract.metadynmeta <- function(object,
                                what = NULL) {
  .CheckOpenMx()
  out <- .MetaExtract(object = object)
  if (!is.null(x = what)) {
    if (
      !is.character(x = what) ||
        length(x = what) != 1L ||
        !(what %in% names(x = out))
    ) {
      stop(
        paste0(
          "`what` must be one of: ",
          paste(
            paste0("\"", names(x = out), "\""),
            collapse = ", "
          ),
          "."
        ),
        call. = FALSE
      )
    }
    out <- out[[what]]
  }
  out
}

#' Convergence of a Fitted Meta-Analysis
#'
#' Returns whether the Stage 2 model in an object of class
#' `metadynmeta` converged:
#' an acceptable status code,
#' a small gradient,
#' a positive definite Hessian,
#' and no parameter at a bound
#' other than the lower bound of the heterogeneity variances.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object An object of class `metadynmeta`.
#' @param prop Logical.
#'   If `TRUE`, return the proportion (0 or 1 for a single fit),
#'   as in the `varmxid` method.
#' @param ... further arguments.
#'
#' @return Returns a logical value,
#'   or a number if `prop = TRUE`.
#'   `NA` for objects created with metaDyn 1.0.4 or earlier.
#'
#' @importFrom fitVARMxID converged
#' @method converged metadynmeta
#' @keywords methods
#' @export
converged.metadynmeta <- function(
  # nolint: object_name_linter. Reason: S3.
  object,
  prop = FALSE,
  ...
) {
  if (is.null(x = object$converged)) {
    # objects from metaDyn 1.0.4 or earlier
    out <- NA
  } else {
    out <- isTRUE(x = object$converged)
  }
  if (isTRUE(x = prop)) {
    out <- mean(x = out)
  }
  out
}
