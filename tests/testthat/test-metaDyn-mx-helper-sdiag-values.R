## ---- test-metaDyn-mx-helper-sdiag-values
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "upper triangle and diagonal set to zero"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagValues(p = 2, val = NULL),
          expected = matrix(data = 0, nrow = 2, ncol = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagValues(p = 2, val = 1:4),
          expected = matrix(data = c(0, 2, 0, 0), nrow = 2)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperSdiagValues(
            p = 2,
            val = matrix(data = 1, nrow = 3, ncol = 3)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-values"
)
