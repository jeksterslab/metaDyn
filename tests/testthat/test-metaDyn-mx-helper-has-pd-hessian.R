## ---- test-metaDyn-mx-helper-has-pd-hessian
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "positive definite, missing, indefinite, condition"),
      code = {
        fit <- .TestNormalFit()
        testthat::expect_true(object = metaDyn:::.MxHelperHasPdHessian(fit))
        testthat::expect_false(
          object = metaDyn:::.MxHelperHasPdHessian(
            fit,
            cond_max = 1,
            check_condition = TRUE
          )
        )
        bad <- fit
        bad@output$hessian <- -fit@output$hessian
        testthat::expect_false(object = metaDyn:::.MxHelperHasPdHessian(bad))
        bad@output$hessian <- NULL
        testthat::expect_false(object = metaDyn:::.MxHelperHasPdHessian(bad))
        bad@output$hessian <- matrix(data = NA_real_, nrow = 2, ncol = 2)
        testthat::expect_false(object = metaDyn:::.MxHelperHasPdHessian(bad))
      }
    )
  },
  text = "test-metaDyn-mx-helper-has-pd-hessian"
)
