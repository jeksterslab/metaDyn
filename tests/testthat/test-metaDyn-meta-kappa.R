## ---- test-metaDyn-meta-kappa
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "dimensions, names, free pattern, vector"),
      code = {
        out <- metaDyn:::.MetaKappa(
          r = 1, znames = "z1",
          kappa_free = NULL,
          kappa_values = NULL,
          kappa_lbound = NULL,
          kappa_ubound = NULL
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("kappa", "kappa_vec")
        )
        testthat::expect_equal(
          object = dim(x = out$kappa$values),
          expected = c(1, 1)
        )
        testthat::expect_equal(
          object = dimnames(x = out$kappa),
          expected = list("z1", "kappa")
        )
        testthat::expect_true(object = all(out$kappa$free))
        testthat::expect_equal(
          object = length(x = out$kappa_vec$labels),
          expected = 1 * 1
        )
        fixed <- metaDyn:::.MetaKappa(
          r = 1, znames = "z1",
          kappa_free = FALSE,
          kappa_values = 0.5,
          kappa_lbound = NULL,
          kappa_ubound = NULL
        )
        testthat::expect_equal(object = names(x = fixed), expected = "kappa")
        testthat::expect_true(object = all(fixed$kappa$values == 0.5))
      }
    )
  },
  text = "test-metaDyn-meta-kappa"
)
