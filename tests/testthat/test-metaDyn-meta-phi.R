## ---- test-metaDyn-meta-phi
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "dimensions, names, free pattern, vector"),
      code = {
        out <- metaDyn:::.MetaPhi(
          p = 2, r = 1, ynames = c("y1", "y2"), znames = "z1",
          phi_free = NULL,
          phi_values = NULL,
          phi_lbound = NULL,
          phi_ubound = NULL
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("phi", "phi_vec")
        )
        testthat::expect_equal(
          object = dim(x = out$phi$values),
          expected = c(1, 2)
        )
        testthat::expect_equal(
          object = dimnames(x = out$phi),
          expected = list("z1", c("y1", "y2"))
        )
        testthat::expect_true(object = all(out$phi$free))
        testthat::expect_equal(
          object = length(x = out$phi_vec$labels),
          expected = 1 * 2
        )
        fixed <- metaDyn:::.MetaPhi(
          p = 2, r = 1, ynames = c("y1", "y2"), znames = "z1",
          phi_free = FALSE,
          phi_values = 0.5,
          phi_lbound = NULL,
          phi_ubound = NULL
        )
        testthat::expect_equal(object = names(x = fixed), expected = "phi")
        testthat::expect_true(object = all(fixed$phi$values == 0.5))
      }
    )
  },
  text = "test-metaDyn-meta-phi"
)
