## ---- test-metaDyn-vech
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "lower triangle by column"),
      code = {
        x <- matrix(data = 1:9, nrow = 3)
        testthat::expect_equal(
          object = metaDyn:::.Vech(x),
          expected = c(1L, 2L, 3L, 5L, 6L, 9L)
        )
        testthat::expect_equal(
          object = metaDyn:::.Vech(matrix(data = 4)),
          expected = 4
        )
      }
    )
  },
  text = "test-metaDyn-vech"
)
