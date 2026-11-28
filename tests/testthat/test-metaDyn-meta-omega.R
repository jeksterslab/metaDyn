## ---- test-metaDyn-meta-omega
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "dimensions, names, free pattern, vector"),
      code = {
        out <- metaDyn:::.MetaOmega(
          m = 1, r = 1, xnames = "x1", znames = "z1",
          omega_free = NULL,
          omega_values = NULL,
          omega_lbound = NULL,
          omega_ubound = NULL
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("omega", "omega_vec")
        )
        testthat::expect_equal(
          object = dim(x = out$omega$values),
          expected = c(1, 1)
        )
        testthat::expect_equal(
          object = dimnames(x = out$omega),
          expected = list("z1", "x1")
        )
        testthat::expect_true(object = all(out$omega$free))
        testthat::expect_equal(
          object = length(x = out$omega_vec$labels),
          expected = 1 * 1
        )
        fixed <- metaDyn:::.MetaOmega(
          m = 1, r = 1, xnames = "x1", znames = "z1",
          omega_free = FALSE,
          omega_values = 0.5,
          omega_lbound = NULL,
          omega_ubound = NULL
        )
        testthat::expect_equal(object = names(x = fixed), expected = "omega")
        testthat::expect_true(object = all(fixed$omega$values == 0.5))
      }
    )
  },
  text = "test-metaDyn-meta-omega"
)
