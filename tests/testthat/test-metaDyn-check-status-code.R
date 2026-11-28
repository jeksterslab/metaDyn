## ---- test-metaDyn-check-status-code
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "code 0, warning codes, and missing codes"),
      code = {
        fit <- .TestNormalFit()
        testthat::expect_equal(
          object = metaDyn:::.CheckStatusCode(fit),
          expected = 0
        )
        bad <- fit
        bad@output$status$code <- 5
        testthat::expect_warning(
          object = metaDyn:::.CheckStatusCode(bad),
          regexp = "status code 5"
        )
        bad@output$status$code <- c(1, 2)
        testthat::expect_error(
          object = metaDyn:::.CheckStatusCode(bad),
          regexp = "not a single non-NA numeric value"
        )
        testthat::expect_error(
          object = metaDyn:::.CheckStatusCode(
            .TestNormalModel(),
            context = "m"
          ),
          regexp = "No OpenMx status code found in `m`"
        )
      }
    )
  },
  text = "test-metaDyn-check-status-code"
)
