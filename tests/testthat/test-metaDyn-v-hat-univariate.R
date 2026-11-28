## ---- test-metaDyn-v-hat-univariate
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "fixed p by 1 matrix named v_hat"),
      code = {
        v <- replicate(n = 4, expr = diag(x = c(0.2, 0.5)), simplify = FALSE)
        out <- metaDyn:::.VHatUnivariate(v = v, p = 2, n = 4)
        testthat::expect_equal(object = names(x = out), expected = "v_hat")
        testthat::expect_equal(
          object = c(out$v_hat$values),
          expected = c(0.2, 0.5)
        )
        testthat::expect_false(object = any(out$v_hat$free))
      }
    )
  },
  text = "test-metaDyn-v-hat-univariate"
)
