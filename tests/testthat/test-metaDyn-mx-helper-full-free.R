## ---- test-metaDyn-mx-helper-full-free
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "default all free; scalar, vector, matrix input"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullFree(m = 2, n = 2, val = NULL),
          expected = matrix(data = TRUE, nrow = 2, ncol = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullFree(m = 2, n = 1, val = FALSE),
          expected = matrix(data = FALSE, nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullFree(
            m = 2,
            n = 1,
            val = c(TRUE, FALSE)
          ),
          expected = matrix(data = c(TRUE, FALSE), nrow = 2, ncol = 1)
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullFree(
            m = 2,
            n = 2,
            val = c(TRUE, FALSE)
          )
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperFullFree(
            m = 2,
            n = 2,
            val = matrix(data = TRUE, nrow = 1, ncol = 2)
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-free"
)
