## ---- test-metaDyn-mx-helper-quiet
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "silent drops output and messages"),
      code = {
        testthat::expect_silent(
          object = out <- metaDyn:::.MxHelperQuiet(
            expr = {
              cat("progress\n")
              message("result")
              1
            }
          )
        )
        testthat::expect_identical(object = out, expected = 1)
      }
    )
    testthat::test_that(
      desc = paste(text, "not silent passes them through"),
      code = {
        testthat::expect_message(
          object = testthat::expect_output(
            object = out <- metaDyn:::.MxHelperQuiet(
              expr = {
                cat("progress\n")
                message("result")
                2
              },
              silent = FALSE
            ),
            regexp = "progress"
          ),
          regexp = "result"
        )
        testthat::expect_identical(object = out, expected = 2)
      }
    )
  },
  text = "test-metaDyn-mx-helper-quiet"
)
