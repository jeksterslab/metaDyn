## ---- test-metaDyn-meta-gamma
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "dimensions, names, free pattern, vector"),
      code = {
        out <- metaDyn:::.MetaGamma(
          p = 2, m = 1, ynames = c("y1", "y2"), xnames = "x1",
          gamma_free = NULL,
          gamma_values = NULL,
          gamma_lbound = NULL,
          gamma_ubound = NULL
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("gamma", "gamma_vec")
        )
        testthat::expect_equal(
          object = dim(x = out$gamma$values),
          expected = c(2, 1)
        )
        testthat::expect_equal(
          object = dimnames(x = out$gamma),
          expected = list(c("y1", "y2"), "x1")
        )
        testthat::expect_true(object = all(out$gamma$free))
        testthat::expect_equal(
          object = length(x = out$gamma_vec$labels),
          expected = 2 * 1
        )
        fixed <- metaDyn:::.MetaGamma(
          p = 2, m = 1, ynames = c("y1", "y2"), xnames = "x1",
          gamma_free = FALSE,
          gamma_values = 0.5,
          gamma_lbound = NULL,
          gamma_ubound = NULL
        )
        testthat::expect_equal(object = names(x = fixed), expected = "gamma")
        testthat::expect_true(object = all(fixed$gamma$values == 0.5))
      }
    )
  },
  text = "test-metaDyn-meta-gamma"
)
