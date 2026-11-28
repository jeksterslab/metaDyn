## ---- test-metaDyn-coef
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "free parameters of the OpenMx model"),
      code = {
        fit <- .TestFit(design = "random")
        out <- stats::coef(object = fit)
        testthat::expect_equal(
          object = out,
          expected = stats::coef(object = fit$output)
        )
        testthat::expect_true(
          object = all(c("alpha_1_1", "alpha_2_1") %in% names(x = out))
        )
      }
    )
  },
  text = "test-metaDyn-coef"
)
