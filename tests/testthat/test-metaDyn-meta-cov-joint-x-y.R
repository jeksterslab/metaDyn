## ---- test-metaDyn-meta-cov-joint-x-y
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "algebra names and dimnames"),
      code = {
        args <- list(
          etaeta = "tau_sqr",
          xnames = "x1",
          ynames = c("y1", "y2"),
          znames = "z1"
        )
        fun <- metaDyn:::.MetaCovJointXY
        args <- args[intersect(
          x = names(x = args),
          y = names(x = formals(fun = fun))
        )]
        out <- do.call(what = fun, args = args)
        names_out <- vapply(
          X = out,
          FUN = function(x) {
            x@name
          },
          FUN.VALUE = character(length = 1)
        )
        testthat::expect_true(object = "expected_covariance" %in% names_out)
        testthat::expect_true(
          object = "expected_covariance_etaeta" %in% names_out
        )
        full <- out[[which(x = names_out == "expected_covariance")]]
        dims <- c(args$znames, args$ynames, args$xnames)
        testthat::expect_setequal(
          object = dimnames(x = full)[[1]],
          expected = dims
        )
        testthat::expect_equal(
          object = dimnames(x = full)[[1]],
          expected = dimnames(x = full)[[2]]
        )
      }
    )
  },
  text = "test-metaDyn-meta-cov-joint-x-y"
)
