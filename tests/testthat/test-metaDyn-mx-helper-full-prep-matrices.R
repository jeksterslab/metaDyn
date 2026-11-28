## ---- test-metaDyn-mx-helper-full-prep-matrices
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "fixed elements lose labels, bounds, and vec labels"),
      code = {
        out <- metaDyn:::.MxHelperFullPrepMatrices(
          m = 2,
          n = 1,
          free_val = c(TRUE, FALSE),
          values = c(0.1, 0.2),
          lbound_val = -1,
          ubound_val = 1,
          vec = TRUE,
          name = "a"
        )
        testthat::expect_equal(
          object = out$labels,
          expected = matrix(data = c("a_1_1", NA), nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = out$vec,
          expected = matrix(data = c("a[1,1]", NA), nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = out$lbound,
          expected = matrix(data = c(-1, NA), nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = out$ubound,
          expected = matrix(data = c(1, NA), nrow = 2, ncol = 1)
        )
        testthat::expect_equal(
          object = out$values,
          expected = matrix(data = c(0.1, 0.2), nrow = 2, ncol = 1)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "vec = FALSE"),
      code = {
        out <- metaDyn:::.MxHelperFullPrepMatrices(
          m = 1,
          n = 1,
          free_val = NULL,
          values = NULL,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = FALSE,
          name = "a"
        )
        testthat::expect_false(object = out$vec)
        testthat::expect_equal(
          object = out$labels,
          expected = matrix(data = "a_1_1")
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-prep-matrices"
)
