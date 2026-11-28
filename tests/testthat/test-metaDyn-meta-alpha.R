## ---- test-metaDyn-meta-alpha
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "p by 1 with labels, values, bounds, vector"),
      code = {
        out <- metaDyn:::.MetaAlpha(
          p = 2,
          ynames = c("y1", "y2"),
          alpha_free = c(TRUE, FALSE),
          alpha_values = c(0.1, 0),
          alpha_lbound = -1,
          alpha_ubound = 1
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("alpha", "alpha_vec")
        )
        testthat::expect_equal(
          object = dimnames(x = out$alpha),
          expected = list(c("y1", "y2"), "alpha")
        )
        testthat::expect_equal(
          object = c(out$alpha$labels),
          expected = c("alpha_1_1", NA)
        )
        testthat::expect_equal(
          object = c(out$alpha$values),
          expected = c(0.1, 0)
        )
        testthat::expect_equal(
          object = c(out$alpha$lbound),
          expected = c(-1, NA)
        )
        testthat::expect_equal(
          object = c(out$alpha_vec$labels),
          expected = "alpha[1,1]"
        )
      }
    )
  },
  text = "test-metaDyn-meta-alpha"
)
