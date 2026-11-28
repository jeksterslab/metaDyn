## ---- test-metaDyn-confint
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "levels, parameters, and interval types"),
      code = {
        fit <- .TestFit(design = "random")
        out <- stats::confint(object = fit)
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("2.5 %", "97.5 %")
        )
        wald <- metaDyn:::.CIWaldMeta(fit, alpha = 0.05)
        testthat::expect_equal(
          object = unname(obj = out),
          expected = unname(obj = wald[, 5:6])
        )
        out <- stats::confint(object = fit, level = 0.9, parm = "alpha[1,1]")
        testthat::expect_equal(object = dim(x = out), expected = c(1, 2))
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("5 %", "95 %")
        )
        out <- stats::confint(
          object = fit,
          parm = 1:2,
          ci_type = "mc",
          nrep = 10L,
          seed = 1
        )
        testthat::expect_equal(
          object = rownames(x = out),
          expected = c("alpha[1,1]", "alpha[2,1]")
        )
        out <- stats::confint(object = fit, robust = TRUE)
        testthat::expect_false(
          object = isTRUE(
            x = all.equal(target = out, current = stats::confint(object = fit))
          )
        )
        robust_fit <- .TestFit(design = "random", robust = TRUE)
        testthat::expect_equal(
          object = stats::confint(object = robust_fit),
          expected = stats::confint(object = fit, robust = TRUE),
          tolerance = 1e-5
        )
        testthat::expect_error(
          object = stats::confint(object = fit, level = c(0.9, 0.95))
        )
        testthat::expect_error(
          object = stats::confint(object = fit, ci_type = "boot")
        )
      }
    )
  },
  text = "test-metaDyn-confint"
)
