## ---- test-metaDyn-mx-helper-sdiag-prep-matrices
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "fixed elements lose labels, bounds, and vec labels"),
      code = {
        free <- matrix(data = FALSE, nrow = 3, ncol = 3)
        free[2, 1] <- TRUE
        out <- metaDyn:::.MxHelperSdiagPrepMatrices(
          p = 3,
          free_val = free,
          values = NULL,
          lbound_val = -2,
          ubound_val = 2,
          vec = TRUE,
          name = "l"
        )
        testthat::expect_equal(
          object = sum(!is.na(x = out$labels)),
          expected = 1
        )
        testthat::expect_equal(object = out$labels[2, 1], expected = "l_2_1")
        testthat::expect_equal(object = out$vec[2, 1], expected = "l[2,1]")
        testthat::expect_true(object = is.na(x = out$lbound[3, 1]))
        testthat::expect_equal(object = out$lbound[2, 1], expected = -2)
        out <- metaDyn:::.MxHelperSdiagPrepMatrices(
          p = 2,
          free_val = NULL,
          values = NULL,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = FALSE,
          name = "l"
        )
        testthat::expect_false(object = out$vec)
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-prep-matrices"
)
