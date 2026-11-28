## ---- test-metaDyn-ci-wald-meta
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "rows and columns; estimates and SEs"),
      code = {
        fit <- .TestFit(design = "random")
        out <- metaDyn:::.CIWaldMeta(fit, alpha = 0.05)
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("est", "se", "z", "p", "2.5%", "97.5%")
        )
        testthat::expect_equal(
          object = rownames(x = out),
          expected = c(
            "alpha[1,1]", "alpha[2,1]",
            "tau_sqr[1,1]", "tau_sqr[2,1]", "tau_sqr[2,2]",
            "i_sqr[1,1]", "i_sqr[2,1]"
          )
        )
        testthat::expect_equal(
          object = unname(obj = out[1:2, "est"]),
          expected = c(metaDyn::extract(object = fit, what = "alpha"))
        )
        testthat::expect_equal(
          object = unname(obj = out[, "97.5%"] - out[, "est"]),
          expected = unname(obj = stats::qnorm(p = 0.975) * out[, "se"])
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "covariate, outcome, and effect rows"),
      code = {
        out <- metaDyn:::.CIWaldMeta(
          .TestFit(design = "distal_covariate"),
          alpha = 0.05
        )
        prefixes <- unique(
          x = sub(pattern = "\\[.*$", replacement = "", x = rownames(x = out))
        )
        testthat::expect_true(
          object = all(
            c(
              "alpha", "gamma", "kappa", "phi", "omega", "psi",
              "tau_sqr", "i_sqr", "de", "ie", "te"
            ) %in% prefixes
          )
        )
        testthat::expect_true(
          object = any(grepl(pattern = "^ie_x1_y1_z1$", x = rownames(x = out)))
        )
        out <- metaDyn:::.CIWaldMeta(
          .TestFit(design = "covariate_stochastic"),
          alpha = 0.05
        )
        testthat::expect_true(
          object = all(c("mu_x[1,1]", "sigma_x[1,1]") %in% rownames(x = out))
        )
      }
    )
  },
  text = "test-metaDyn-ci-wald-meta"
)
