## ---- test-metaDyn-mx-helper-sdiag-free
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "only the strictly lower triangle can be free"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagFree(p = 2, val = NULL),
          expected = matrix(data = c(FALSE, TRUE, FALSE, FALSE), nrow = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagFree(p = 2, val = FALSE),
          expected = matrix(data = FALSE, nrow = 2, ncol = 2)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperSdiagFree(
            p = 2,
            val = matrix(data = TRUE, nrow = 1, ncol = 1)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-free"
)
