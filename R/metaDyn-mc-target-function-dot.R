#' Compile Monte Carlo Targets to an R Function
#'
#' Reads, once, the matrices and algebras that the targets depend on and
#' returns a function of the free parameters that evaluates the targets
#' in R, following the rules of `OpenMx::mxEval(compute = TRUE)`:
#' arguments are evaluated first, `[` gets `drop = FALSE`,
#' and the operands of `*`, `^`, `/`, `+`, and `-` are coerced as in
#' OpenMx. This avoids preparing the whole model for every target and
#' every draw.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param model Fitted OpenMx model.
#' @param targets Character vector. Names of matrices or algebras.
#' @param pars Character vector. Names of the free parameters,
#'   in the order of the draws.
#' @return Returns a function of a numeric vector (the free parameters)
#'   that returns a named list with one numeric vector per target,
#'   or `NA` with the attribute `reason`
#'   when the model holds something the compiler does not handle.
#'
#' @family Meta-Analysis of Dynamic Parameters Functions
#' @keywords metaDyn ci internal
#' @noRd
.MCTargetFunction <- function(model,
                              targets,
                              pars) {
  .Unsupported <- function(reason) {
    structure(
      .Data = NA,
      reason = reason
    )
  }
  if (length(x = model@submodels) > 0L) {
    out <- .Unsupported("the model has submodels")
  } else {
    mats <- model@matrices
    algs <- model@algebras
    avail <- c(names(x = mats), names(x = algs))
    prefix <- paste0(model@name, ".")
    .Local <- function(x) {
      own <- startsWith(x = x, prefix = prefix)
      x[own] <- substring(text = x, first = nchar(x = prefix) + 1L)[own]
      x
    }
    .Bracket <- function(labels) {
      list(
        name = .Local(sub(pattern = "\\[.*$", replacement = "", x = labels)),
        row = as.integer(
          x = sub(
            pattern = "^.*\\[([0-9]+),.*$",
            replacement = "\\1",
            x = labels
          )
        ),
        col = as.integer(
          x = sub(pattern = "^.*,([0-9]+)\\]$", replacement = "\\1", x = labels)
        )
      )
    }
    .Deps <- function(name) {
      if (name %in% names(x = algs)) {
        symbols <- .Local(
          all.names(expr = algs[[name]]@formula, functions = FALSE)
        )
        unknown <- setdiff(x = symbols, y = avail)
        if (length(x = unknown) > 0L) {
          stop(
            paste(
              "algebra", name, "uses",
              paste(unknown, collapse = ", ")
            ),
            call. = FALSE
          )
        }
        unique(x = symbols)
      } else {
        m <- mats[[name]]
        if (any(m@.squareBrackets)) {
          refs <- unique(x = .Bracket(m@labels[m@.squareBrackets])$name)
          unknown <- setdiff(x = refs, y = avail)
          if (length(x = unknown) > 0L) {
            stop(
              paste(
                "matrix", name, "refers to",
                paste(unknown, collapse = ", ")
              ),
              call. = FALSE
            )
          }
          refs
        } else {
          character(length = 0)
        }
      }
    }
    # dependency order (depth-first)
    state <- new.env(parent = emptyenv())
    state$order <- character(length = 0)
    state$visiting <- character(length = 0)
    .Visit <- function(name) {
      if (!(name %in% state$order)) {
        if (name %in% state$visiting) {
          stop(paste("circular reference at", name), call. = FALSE)
        }
        state$visiting <- c(state$visiting, name)
        for (dep in .Deps(name)) {
          .Visit(dep)
        }
        state$order <- c(state$order, name)
      }
      invisible(x = NULL)
    }
    built <- tryCatch(
      expr = {
        for (name in targets) {
          .Visit(name)
        }
        TRUE
      },
      error = function(e) {
        conditionMessage(c = e)
      }
    )
    if (!isTRUE(x = built)) {
      out <- .Unsupported(built)
    } else {
      order <- state$order
      # matrices: values, positions of the free parameters, and references
      mat_info <- list()
      reason <- NULL
      for (name in intersect(x = order, y = names(x = mats))) {
        m <- mats[[name]]
        labels <- m@labels
        bracket <- m@.squareBrackets
        plain <- !is.na(x = labels) & !bracket
        if (any(m@free & is.na(x = labels))) {
          reason <- paste("matrix", name, "has unlabeled free values")
          break
        }
        if (any(
          plain & !(labels %in% pars) & grepl(pattern = "^data\\.", x = labels)
        )) {
          reason <- paste("matrix", name, "uses definition variables")
          break
        }
        set <- which(x = plain & labels %in% pars)
        refs <- which(x = bracket)
        mat_info[[name]] <- list(
          values = m@values,
          dimnames = dimnames(x = m),
          set = set,
          par = match(x = labels[set], table = pars),
          refs = refs,
          bracket = if (length(x = refs) > 0L) {
            .Bracket(labels[refs])
          } else {
            NULL
          }
        )
      }
      if (!is.null(x = reason)) {
        out <- .Unsupported(reason)
      } else {
        alg_info <- lapply(
          X = algs[intersect(x = order, y = names(x = algs))],
          FUN = function(a) {
            list(
              formula = a@formula,
              dimnames = dimnames(x = a)
            )
          }
        )
        arith <- c("*", "^", "/", "+", "-")
        openmx <- asNamespace(ns = "OpenMx")
        .Coerce <- function(x) {
          if (!is.numeric(x = x) || length(x = x) > 1L) {
            as.matrix(x = x)
          } else if (is.matrix(x = x) && length(x = x) == 1L) {
            as.numeric(x = x)
          } else {
            x
          }
        }
        .Eval <- function(formula, values) {
          if (is.symbol(x = formula)) {
            key <- .Local(as.character(x = formula))
            values[[key]]
          } else if (!is.call(x = formula)) {
            formula
          } else {
            op <- as.character(x = formula[[1L]])
            args <- lapply(
              X = as.list(x = formula)[-1L],
              FUN = .Eval,
              values = values
            )
            if (length(x = formula) == 4L && identical(x = op, y = "[")) {
              args$drop <- FALSE
              for (k in 2:3) {
                empty <- is.matrix(x = args[[k]]) &&
                  identical(x = dim(x = args[[k]]), y = c(0L, 0L))
                if (empty) {
                  args[[k]] <- TRUE
                }
              }
            }
            if (length(x = formula) == 3L && op %in% arith) {
              args[[1L]] <- .Coerce(args[[1L]])
              args[[2L]] <- .Coerce(args[[2L]])
            }
            do.call(what = op, args = args, envir = openmx)
          }
        }
        out <- function(theta) {
          values <- list()
          for (name in order) {
            if (name %in% names(x = mat_info)) {
              info <- mat_info[[name]]
              v <- info$values
              v[info$set] <- theta[info$par]
              if (length(x = info$refs) > 0L) {
                for (k in seq_along(along.with = info$refs)) {
                  v[info$refs[k]] <- values[[info$bracket$name[k]]][
                    info$bracket$row[k],
                    info$bracket$col[k]
                  ]
                }
              }
              if (!is.null(x = info$dimnames)) {
                dimnames(x = v) <- info$dimnames
              }
            } else {
              info <- alg_info[[name]]
              v <- as.matrix(x = .Eval(info$formula, values))
              if (!is.null(x = info$dimnames)) {
                dimnames(x = v) <- info$dimnames
              }
            }
            values[[name]] <- v
          }
          out <- lapply(
            X = targets,
            FUN = function(name) {
              c(values[[name]])
            }
          )
          names(x = out) <- targets
          out
        }
      }
    }
  }
  out
}
