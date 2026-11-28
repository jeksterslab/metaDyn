## ---- test-metaDyn-vcov
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "normal and robust"),
      code = {
        fit <- .TestFit(design = "random")
        out <- stats::vcov(object = fit)
        k <- length(x = stats::coef(object = fit))
        testthat::expect_equal(object = dim(x = out), expected = c(k, k))
        testthat::expect_true(object = isSymmetric(object = unname(obj = out)))
        robust <- stats::vcov(object = fit, robust = TRUE)
        testthat::expect_equal(object = dim(x = robust), expected = c(k, k))
        testthat::expect_false(
          object = isTRUE(x = all.equal(target = robust, current = out))
        )
        robust_fit <- .TestFit(design = "random", robust = TRUE)
        testthat::expect_equal(
          object = stats::vcov(object = robust_fit),
          expected = robust,
          tolerance = 1e-5
        )
        testthat::expect_equal(
          object = stats::vcov(object = robust_fit, robust = FALSE),
          expected = out,
          tolerance = 1e-5
        )
      }
    )
  },
  text = "test-metaDyn-vcov"
)
