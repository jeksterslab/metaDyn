## ---- test-metaDyn-mx-helper-full-bound
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "NULL and all-NA give an NA matrix"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullBound(m = 2, n = 3, val = NULL),
          expected = matrix(data = NA, nrow = 2, ncol = 3)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullBound(m = 2, n = 1, val = NA),
          expected = matrix(data = NA, nrow = 2, ncol = 1)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "scalar, vector, and matrix input"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullBound(m = 2, n = 2, val = -1),
          expected = matrix(data = -1, nrow = 2, ncol = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullBound(m = 2, n = 2, val = 1:4),
          expected = matrix(data = 1:4, nrow = 2, ncol = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullBound(
            m = 1,
            n = 2,
            val = matrix(data = 1:2, nrow = 1)
          ),
          expected = matrix(data = 1:2, nrow = 1)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullBound(m = 2, n = 2, val = 1:3)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullBound(
            m = 2,
            n = 2,
            val = matrix(data = 1:2, nrow = 1)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-bound"
)
