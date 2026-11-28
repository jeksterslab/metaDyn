## ---- test-metaDyn-v
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "symmetric matrix of data labels"),
      code = {
        out <- metaDyn:::.V(vnames = c("v11", "v21", "v22"), p = 2)
        testthat::expect_s4_class(object = out[[1]], class = "SymmMatrix")
        testthat::expect_equal(object = out[[1]]@name, expected = "v")
        testthat::expect_equal(
          object = out[[1]]$labels,
          expected = matrix(
            data = c("data.v11", "data.v21", "data.v21", "data.v22"),
            nrow = 2
          )
        )
      }
    )
  },
  text = "test-metaDyn-v"
)
