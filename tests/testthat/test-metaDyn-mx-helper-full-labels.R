## ---- test-metaDyn-mx-helper-full-labels
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "underscore and bracket labels"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullLabels(
            m = 2, n = 2, name = "a", sep = "underscore"
          ),
          expected = matrix(
            data = c("a_1_1", "a_2_1", "a_1_2", "a_2_2"),
            nrow = 2,
            ncol = 2
          )
        )
        testthat::expect_equal(
          object = metaDyn:::.MxHelperFullLabels(
            m = 2, n = 1, name = "a", sep = "bracket"
          ),
          expected = matrix(data = c("a[1,1]", "a[2,1]"), nrow = 2, ncol = 1)
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-labels"
)
