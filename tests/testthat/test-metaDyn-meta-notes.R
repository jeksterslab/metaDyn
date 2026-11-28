## ---- test-metaDyn-meta-notes
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "nothing, non-convergence, and adjusted v"),
      code = {
        testthat::expect_length(
          object = metaDyn:::.MetaNotes(
            list(converged = TRUE, v_adjusted = c(FALSE, FALSE))
          ),
          n = 0
        )
        testthat::expect_length(object = metaDyn:::.MetaNotes(list()), n = 0)
        out <- metaDyn:::.MetaNotes(
          list(converged = FALSE, v_adjusted = c(TRUE, FALSE, TRUE))
        )
        testthat::expect_length(object = out, n = 2)
        testthat::expect_match(object = out[1], regexp = "did not converge")
        testthat::expect_match(
          object = out[2],
          regexp = "^2 of 3 sampling covariance"
        )
      }
    )
  },
  text = "test-metaDyn-meta-notes"
)
