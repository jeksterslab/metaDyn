## ---- test-external-metaDyn-reference
# Results check: every exported function and method, run on the examples
# frozen in `reference/metaDyn-examples.txt` with fixed seeds
# (small `n`; `seed = 42` and `ncores = 1` in every fit; Monte Carlo
# intervals with `seed = 1`, once with two workers), against the
# reference outputs in `reference/metaDyn-reference.csv`
# (one row per call: a hash and summaries of the numbers it returns).
# A fitted `metadynmeta` object is reduced to the numbers that do not
# depend on the clock: the stored arguments (`y`, `v`, ...), `converged`,
# `v_adjusted`, `parameters`, `tau_sqr_boundary`, `admissible`, the
# robust output, and the -2 log-likelihood, estimates and standard errors
# of the OpenMx fit.
# The stage 1 fits (fitVARMxID) are not checked here; fitVARMxID's own
# results check covers them.
# The first run, without the CSV, writes it.
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 folder,
                 tol) {
    message(text)
    examples_file <- file.path(folder, "metaDyn-examples.txt")
    reference_file <- file.path(folder, "metaDyn-reference.csv")
    lines <- readLines(con = examples_file)
    starts <- grep(pattern = "^## ---- ", x = lines)
    ends <- c(starts[-1] - 1, length(x = lines))
    funs <- sub(pattern = "^## ---- ", replacement = "", x = lines[starts])
    wrapped <- list(
      print = base::print,
      summary = base::summary,
      confint = stats::confint,
      vcov = stats::vcov,
      coef = stats::coef,
      converged = getExportedValue(ns = "metaDyn", name = "converged"),
      extract = getExportedValue(ns = "metaDyn", name = "extract")
    )
    Strip <- function(object) {
      if (!inherits(x = object, what = "metadynmeta")) {
        object
      } else {
        list(
          args = object$args,
          converged = object$converged,
          v_adjusted = object$v_adjusted,
          parameters = object$parameters,
          tau_sqr_boundary = object$tau_sqr_boundary,
          admissible = object$admissible,
          robust = object$robust,
          minimum = object$output$output$minimum,
          estimate = object$output$output$estimate,
          standard_errors = object$output$output$standardErrors
        )
      }
    }
    Numbers <- function(object) {
      out <- rapply(
        object = list(Strip(object = object)),
        f = function(x) {
          if (is.numeric(x = x) || is.logical(x = x)) {
            as.double(x = x)
          } else {
            NULL
          }
        },
        how = "unlist"
      )
      out <- as.double(x = unname(obj = out))
      out[is.finite(x = out)]
    }
    rows <- lapply(
      X = seq_along(along.with = funs),
      FUN = function(k) {
        fun <- funs[k]
        calls <- list()
        labels <- character(length = 0)
        env <- new.env(parent = globalenv())
        targets <- c(
          stats::setNames(
            object = list(
              getExportedValue(ns = "metaDyn", name = fun)
            ),
            nm = fun
          ),
          wrapped[setdiff(x = names(x = wrapped), y = fun)]
        )
        for (name in names(x = targets)) {
          local(
            expr = {
              target <- targets[[name]]
              label <- name
              assign(
                x = name,
                value = function(...) {
                  utils::capture.output(
                    out <- target(...)
                  )
                  calls[length(x = calls) + 1] <<- list(out)
                  labels[length(x = labels) + 1] <<- label
                  out
                },
                envir = env
              )
            }
          )
        }
        set.seed(seed = 42)
        exprs <- parse(text = lines[seq(from = starts[k], to = ends[k])])
        for (expr in exprs) {
          eval(expr = expr, envir = env)
        }
        do.call(
          what = rbind,
          args = lapply(
            X = seq_along(along.with = calls),
            FUN = function(j) {
              numbers <- Numbers(object = calls[[j]])
              data.frame(
                fun = fun,
                call = j,
                what = labels[j],
                hash = digest::digest(object = numbers),
                n = length(x = numbers),
                sum = sum(numbers),
                sum_abs = sum(abs(x = numbers)),
                sum_sq = sum(numbers^2)
              )
            }
          )
        )
      }
    )
    current <- do.call(what = rbind, args = rows)
    if (!file.exists(reference_file)) {
      utils::write.csv(
        x = current,
        file = reference_file,
        row.names = FALSE
      )
      message(text, ": reference written: ", reference_file)
    } else {
      reference <- utils::read.csv(file = reference_file)
      message(
        text, ": ",
        sum(current$hash == reference$hash), " of ", nrow(x = reference),
        " calls identical to the bit"
      )
      if (nrow(x = current) == nrow(x = reference)) {
        differ <- current$hash != reference$hash
        if (any(differ)) {
          message(
            text, ": not identical: ",
            paste(
              current$fun[differ], current$call[differ], current$what[differ],
              sep = "/", collapse = ", "
            )
          )
        }
      }
      testthat::test_that(
        desc = paste(text, "matches the reference outputs"),
        code = {
          testthat::expect_equal(
            object = current[, c("fun", "call", "what", "n")],
            expected = reference[, c("fun", "call", "what", "n")]
          )
          testthat::expect_equal(
            object = current[, c("sum", "sum_abs", "sum_sq")],
            expected = reference[, c("sum", "sum_abs", "sum_sq")],
            tolerance = tol
          )
        }
      )
    }
    current
  },
  text = "test-external-metaDyn-reference",
  folder = rprojroot::is_rstudio_project$find_file(
    ".setup",
    "tests-external",
    "reference"
  ),
  tol = 1e-06
)
