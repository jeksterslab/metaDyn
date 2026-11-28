## ---- test-metaDyn-mx-helper-ensure-good-hessian
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "non-models are returned as is"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperEnsureGoodHessian("x"),
          expected = "x"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a good fit stays good"),
      code = {
        out <- suppressMessages(
          expr = metaDyn:::.MxHelperEnsureGoodHessian(
            .TestNormalFit(),
            tries_explore = 1,
            tries_local = 1,
            max_attempts = 1
          )
        )
        testthat::expect_s4_class(object = out, class = "MxModel")
        testthat::expect_false(object = metaDyn:::.MxHelperNeedsRescue(out))
      }
    )
    testthat::test_that(
      desc = paste(text, "a bound solution returns a fitted model"),
      code = {
        testthat::skip_on_cran()
        out <- suppressWarnings(
          expr = suppressMessages(
            expr = metaDyn:::.MxHelperEnsureGoodHessian(
              .TestNormalModel(mu_ubound = 0.5),
              tries_explore = 1,
              tries_local = 1,
              max_attempts = 2
            )
          )
        )
        testthat::expect_s4_class(object = out, class = "MxModel")
        testthat::expect_false(object = is.null(x = out$output$status$code))
      }
    )
  },
  text = "test-metaDyn-mx-helper-ensure-good-hessian"
)
