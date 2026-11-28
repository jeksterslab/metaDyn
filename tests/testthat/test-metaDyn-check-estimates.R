## ---- test-metaDyn-check-estimates
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "names, adjusted flags, and positive definiteness"),
      code = {
        good <- matrix(data = c(2, 0.5, 0.5, 1), nrow = 2)
        singular <- matrix(data = c(1, 1, 1, 1), nrow = 2)
        tiny <- good * 1e-9
        y <- list(a = c(1, 2), b = c(3, 4), c = c(5, 6))
        v <- list(a = good, b = singular, c = tiny)
        out <- metaDyn:::.CheckEstimates(
          y = y,
          v = v,
          ynames = c("y1", "y2")
        )
        testthat::expect_equal(
          object = out$adjusted,
          expected = c(a = FALSE, b = TRUE, c = FALSE)
        )
        testthat::expect_equal(
          object = names(x = out$y$a),
          expected = c("y1", "y2")
        )
        testthat::expect_equal(
          object = names(x = out$v),
          expected = c("a", "b", "c")
        )
        testthat::expect_equal(
          object = dimnames(x = out$v$b),
          expected = list(c("y1", "y2"), c("y1", "y2"))
        )
        testthat::expect_equal(object = unname(obj = out$v$a), expected = good)
        testthat::expect_equal(object = unname(obj = out$v$c), expected = tiny)
        testthat::expect_gt(
          object = min(eigen(x = out$v$b, only.values = TRUE)$values),
          expected = 0
        )
      }
    )
  },
  text = "test-metaDyn-check-estimates"
)
