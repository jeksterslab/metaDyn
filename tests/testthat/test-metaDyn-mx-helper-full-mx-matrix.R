## ---- test-metaDyn-mx-helper-full-mx-matrix
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "matrix and vector of free elements"),
      code = {
        out <- metaDyn:::.MxHelperFullMxMatrix(
          m = 2,
          n = 2,
          free_val = matrix(data = c(TRUE, TRUE, FALSE, TRUE), nrow = 2),
          values = 1:4,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = TRUE,
          row = c("r1", "r2"),
          col = c("c1", "c2"),
          name = "a"
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("a", "a_vec")
        )
        testthat::expect_s4_class(object = out$a, class = "MxMatrix")
        testthat::expect_equal(
          object = dimnames(x = out$a),
          expected = list(c("r1", "r2"), c("c1", "c2"))
        )
        testthat::expect_equal(
          object = unname(obj = out$a$values),
          expected = matrix(data = as.numeric(x = 1:4), nrow = 2)
        )
        testthat::expect_equal(
          object = c(out$a_vec$labels),
          expected = c("a[1,1]", "a[2,1]", "a[2,2]")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "default dimnames; no vector when nothing is free"),
      code = {
        out <- metaDyn:::.MxHelperFullMxMatrix(
          m = 2,
          n = 1,
          free_val = FALSE,
          values = NULL,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = TRUE,
          row = NULL,
          col = NULL,
          name = "a"
        )
        testthat::expect_equal(object = names(x = out), expected = "a")
        testthat::expect_equal(
          object = dimnames(x = out$a),
          expected = list(c("i_1", "i_2"), "j_1")
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-full-mx-matrix"
)
