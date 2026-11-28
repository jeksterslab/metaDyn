## ---- test-metaDyn-mx-helper-sdiag-labels
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "labels only below the diagonal"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagLabels(
            p = 2,
            name = "l",
            sep = "underscore"
          ),
          expected = matrix(data = c(NA, "l_2_1", NA, NA), nrow = 2)
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperSdiagLabels(
            p = 2,
            name = "l",
            sep = "bracket"
          ),
          expected = matrix(data = c(NA, "l[2,1]", NA, NA), nrow = 2)
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-labels"
)
