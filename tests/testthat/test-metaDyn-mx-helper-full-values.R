## ---- test-metaDyn-mx-helper-full-values
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "default zeros; scalar, vector, matrix input"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullValues(m = 2, n = 2, val = NULL),
          expected = matrix(data = 0, nrow = 2, ncol = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullValues(m = 2, n = 1, val = 0.5),
          expected = matrix(data = 0.5, nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullValues(m = 1, n = 3, val = 1:3),
          expected = matrix(data = 1:3, nrow = 1, ncol = 3)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullValues(m = 2, n = 2, val = 1:3)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullValues(
            m = 2,
            n = 2,
            val = matrix(data = 0, nrow = 3, ncol = 3)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-values"
)
