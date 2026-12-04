## ---- test-metaDyn-mx-helper-is-good-fit
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "good, unfitted, and strict gradient"),
      code = {
        fit <- .TestNormalFit()
        testthat::expect_true(object = metaDyn:::.MxHelperIsGoodFit(fit))
        testthat::expect_false(
          object = metaDyn:::.MxHelperIsGoodFit(.TestNormalModel())
        )
        testthat::expect_false(
          object = metaDyn:::.MxHelperIsGoodFit(
            x = fit,
            grad_tol = 0,
            nd_tol = NULL
          )
        )
        testthat::expect_false(
          object = metaDyn:::.MxHelperIsGoodFit(fit, ok_codes = 1L)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "non-finite fit"),
      code = {
        fit <- .TestNormalFit()
        fit@output$fit <- NA_real_
        testthat::expect_false(object = metaDyn:::.MxHelperIsGoodFit(fit))
        testthat::expect_true(
          object = is.logical(
            x = metaDyn:::.MxHelperIsGoodFit(fit, require_finite_fit = FALSE)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-is-good-fit"
)
