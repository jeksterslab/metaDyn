## ---- test-metaDyn-meta-mu-x
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "dimensions, names, free pattern, vector"),
      code = {
        out <- metaDyn:::.MetaMuX(
          m = 1, xnames = "x1",
          mu_x_free = NULL,
          mu_x_values = NULL,
          mu_x_lbound = NULL,
          mu_x_ubound = NULL
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("mu_x", "mu_x_vec")
        )
        testthat::expect_equal(
          object = dim(x = out$mu_x$values),
          expected = c(1, 1)
        )
        testthat::expect_equal(
          object = dimnames(x = out$mu_x),
          expected = list("x1", "mu_x")
        )
        testthat::expect_true(object = all(out$mu_x$free))
        testthat::expect_equal(
          object = length(x = out$mu_x_vec$labels),
          expected = 1 * 1
        )
        fixed <- metaDyn:::.MetaMuX(
          m = 1, xnames = "x1",
          mu_x_free = FALSE,
          mu_x_values = 0.5,
          mu_x_lbound = NULL,
          mu_x_ubound = NULL
        )
        testthat::expect_equal(object = names(x = fixed), expected = "mu_x")
        testthat::expect_true(object = all(fixed$mu_x$values == 0.5))
      }
    )
  },
  text = "test-metaDyn-meta-mu-x"
)
