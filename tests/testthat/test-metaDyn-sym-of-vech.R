## ---- test-metaDyn-sym-of-vech
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "inverse of .Vech for symmetric matrices"),
      code = {
        x <- matrix(data = c(4, 1, 2, 1, 5, 3, 2, 3, 6), nrow = 3)
        out <- metaDyn:::.SymofVech(
          x = metaDyn:::.Vech(x),
          k = 3
        )
        testthat::expect_equal(object = out, expected = x)
        testthat::expect_true(object = isSymmetric(object = out))
      }
    )
  },
  text = "test-metaDyn-sym-of-vech"
)
