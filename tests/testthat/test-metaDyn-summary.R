## ---- test-metaDyn-summary
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "Wald, Monte Carlo, robust, attributes"),
      code = {
        fit <- .TestFit(design = "random")
        out <- summary(object = fit)
        testthat::expect_s3_class(object = out, class = "summary.metadynmeta")
        testthat::expect_equal(
          object = attr(x = out, which = "alpha"),
          expected = 0.05
        )
        testthat::expect_equal(
          object = attr(x = out, which = "type"),
          expected = "normal"
        )
        testthat::expect_equal(
          object = attr(x = out, which = "ci_type"),
          expected = "wald"
        )
        testthat::expect_equal(
          object = attr(x = out, which = "code"),
          expected = 0
        )
        testthat::expect_equal(
          object = unclass(x = out)[, , drop = FALSE],
          expected = metaDyn:::.CIWaldMeta(fit, alpha = 0.05),
          check.attributes = FALSE
        )
        out <- summary(
          object = fit,
          alpha = 0.1,
          ci_type = "mc",
          nrep = 10L,
          seed = 1
        )
        testthat::expect_equal(
          object = attr(x = out, which = "ci_type"),
          expected = "mc"
        )
        testthat::expect_true(object = "95%" %in% colnames(x = out))
        out <- summary(object = fit, robust = TRUE)
        testthat::expect_equal(
          object = attr(x = out, which = "type"),
          expected = "robust"
        )
        robust_fit <- .TestFit(design = "random", robust = TRUE)
        testthat::expect_equal(
          object = attr(x = summary(object = robust_fit), which = "type"),
          expected = "robust"
        )
        testthat::expect_equal(
          object = attr(
            x = summary(object = robust_fit, robust = FALSE),
            which = "type"
          ),
          expected = "normal"
        )
        testthat::expect_error(object = summary(object = fit, ci_type = "boot"))
      }
    )
  },
  text = "test-metaDyn-summary"
)
