## ---- test-metaDyn-mx-helper-sdiag-bound
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "strictly lower triangle kept, the rest NA"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagBound(p = 2, val = NULL),
          expected = matrix(data = NA, nrow = 2, ncol = 2)
        )
        out <- metaDyn:::.MxHelperSdiagBound(p = 2, val = 1:4)
        testthat::expect_equal(
          object = out,
          expected = matrix(data = c(NA, 2, NA, NA), nrow = 2)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperSdiagBound(
            p = 2,
            val = matrix(data = 1, nrow = 3, ncol = 3)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-bound"
)
