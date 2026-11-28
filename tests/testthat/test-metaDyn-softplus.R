## ---- test-metaDyn-softplus
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::skip_on_cran()
    set.seed(seed = 42)
    testthat::test_that(
      desc = paste(text, "uc_d softplus-transforms back to d"),
      code = {
        testthat::skip_on_cran()
        A <- matrix(data = stats::rnorm(n = 9), nrow = 3, ncol = 3)
        X <- crossprod(x = A) + diag(x = 1e-6, nrow = 3)
        out <- metaDyn:::.MxHelperLDL(X)
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSoftplus(out$uc_d),
          expected = out$d,
          tolerance = 1e-10
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "Softplus and InvSoftplus are numerical inverses"),
      code = {
        testthat::skip_on_cran()
        x <- stats::rnorm(n = 100)
        y <- metaDyn:::.MxHelperSoftplus(x)
        x_rec <- metaDyn:::.MxHelperInvSoftplus(y)
        testthat::expect_equal(
          object = x_rec,
          expected = x,
          tolerance = 1e-10
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "Softplus output is strictly positive"),
      code = {
        testthat::skip_on_cran()
        x <- c(-50, -5, 0, 5, 50)
        y <- metaDyn:::.MxHelperSoftplus(x)
        testthat::expect_true(
          object = all(y > 0)
        )
        testthat::expect_true(
          object = all(is.finite(x = y))
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "Expect error"),
      code = {
        testthat::skip_on_cran()
        x <- c(-50, -5, 0, 5, 50)
        testthat::expect_error(
          object = metaDyn:::.MxHelperInvSoftplus(x)
        )
      }
    )
  },
  text = "test-metaDyn-softplus"
)
