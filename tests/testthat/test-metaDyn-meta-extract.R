## ---- test-metaDyn-meta-extract
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "all blocks, with names"),
      code = {
        out <- metaDyn:::.MetaExtract(.TestFit(design = "random"))
        testthat::expect_equal(
          object = names(x = out),
          expected = c(
            "alpha", "beta", "gamma", "mu_x", "sigma_x", "kappa",
            "phi", "omega", "psi", "tau_sqr", "i_sqr"
          )
        )
        testthat::expect_equal(
          object = dimnames(x = out$tau_sqr)[[1]],
          expected = c("y1", "y2")
        )
        testthat::expect_equal(
          object = rownames(x = out$i_sqr),
          expected = c("y1", "y2")
        )
        testthat::expect_true(object = all(out$i_sqr > 0 & out$i_sqr < 1))
        out <- metaDyn:::.MetaExtract(.TestFit(design = "distal_covariate"))
        testthat::expect_equal(object = dim(x = out$psi), expected = c(1, 1))
        testthat::expect_equal(object = dim(x = out$omega), expected = c(1, 1))
        out <- metaDyn:::.MetaExtract(.TestFit(design = "covariate_stochastic"))
        testthat::expect_equal(
          object = dimnames(x = out$sigma_x)[[1]],
          expected = rownames(x = out$mu_x)
        )
        testthat::expect_equal(object = dim(x = out$gamma), expected = c(2, 1))
      }
    )
  },
  text = "test-metaDyn-meta-extract"
)
