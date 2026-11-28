## ---- test-metaDyn-mx-helper-inv-softplus
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "small and large branches invert softplus"),
      code = {
        x <- c(1e-6, 0.5, 1, 19, 21, 50, 700)
        out <- metaDyn:::.MxHelperInvSoftplus(x)
        testthat::expect_true(object = all(is.finite(x = out)))
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSoftplus(out),
          expected = x,
          tolerance = 1e-10
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "missing values pass through; non-positive stop"),
      code = {
        testthat::expect_true(
          object = is.na(x = metaDyn:::.MxHelperInvSoftplus(c(1, NA))[2])
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperInvSoftplus(0),
          regexp = "strictly positive"
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-inv-softplus"
)
