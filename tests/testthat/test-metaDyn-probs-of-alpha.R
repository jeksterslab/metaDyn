## ---- test-metaDyn-probs-of-alpha
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "two-sided probabilities, sorted"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.ProbsofAlpha(alpha = 0.05),
          expected = c(0.025, 0.975)
        )
        testthat::expect_equal(
          object = metaDyn:::.ProbsofAlpha(),
          expected = c(0.0005, 0.005, 0.025, 0.975, 0.995, 0.9995)
        )
      }
    )
  },
  text = "test-metaDyn-probs-of-alpha"
)
