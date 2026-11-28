## ---- test-metaDyn-average-within-univariate
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "typical within variance (Higgins and Thompson)"),
      code = {
        v <- list(diag(x = c(1, 2)), diag(x = c(2, 4)), diag(x = c(4, 8)))
        w <- cbind(c(1, 1 / 2, 1 / 4), c(1 / 2, 1 / 4, 1 / 8))
        expected <- (
          3 - 1
        ) * colSums(x = w) / (colSums(x = w)^2 - colSums(x = w^2))
        testthat::expect_equal(
          object = metaDyn:::.AverageWithinUnivariate(v = v, n = 3),
          expected = expected
        )
        same <- replicate(n = 5, expr = diag(x = c(0.2, 0.5)), simplify = FALSE)
        testthat::expect_equal(
          object = metaDyn:::.AverageWithinUnivariate(v = same, n = 5),
          expected = c(0.2, 0.5)
        )
      }
    )
  },
  text = "test-metaDyn-average-within-univariate"
)
