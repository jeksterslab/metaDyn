## ---- test-metaDyn-ci-wald
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "z intervals"),
      code = {
        est <- c(a = 1, b = -2)
        se <- c(0.5, 1)
        out <- metaDyn:::.CIWald(
          est = est,
          se = se,
          alpha = 0.05,
          z = TRUE
        )
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("est", "se", "z", "p", "2.5%", "97.5%")
        )
        testthat::expect_equal(
          object = unname(obj = out[, "z"]),
          expected = unname(obj = est / se)
        )
        testthat::expect_equal(
          object = unname(obj = out[, "p"]),
          expected = unname(obj = 2 * stats::pnorm(q = -abs(x = est / se)))
        )
        testthat::expect_equal(
          object = unname(obj = out[, "2.5%"]),
          expected = unname(obj = est + stats::qnorm(p = 0.025) * se)
        )
        testthat::expect_equal(
          object = unname(obj = out[, "97.5%"]),
          expected = unname(obj = est + stats::qnorm(p = 0.975) * se)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "test only and theta"),
      code = {
        out <- metaDyn:::.CIWald(
          est = 1,
          se = 0.5,
          theta = 1,
          alpha = 0.05,
          z = TRUE,
          test = TRUE
        )
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("est", "se", "z", "p")
        )
        testthat::expect_equal(object = unname(obj = out[, "z"]), expected = 0)
        testthat::expect_equal(object = unname(obj = out[, "p"]), expected = 1)
      }
    )
    testthat::test_that(
      desc = paste(text, "t intervals"),
      code = {
        out <- metaDyn:::.CIWald(
          est = 1,
          se = 0.5,
          alpha = 0.05,
          z = FALSE,
          df = 10
        )
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("est", "se", "t", "df", "p", "2.5%", "97.5%")
        )
        testthat::expect_equal(
          object = unname(obj = out[, "97.5%"]),
          expected = 1 + stats::qt(p = 0.975, df = 10) * 0.5
        )
      }
    )
  },
  text = "test-metaDyn-ci-wald"
)
