## ---- test-metaDyn-mx-helper-sdiag-mx-matrix
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "Sdiag matrix and vector of free elements"),
      code = {
        out <- metaDyn:::.MxHelperSdiagMxMatrix(
          p = 3,
          free_val = NULL,
          values = NULL,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = TRUE,
          row = NULL,
          col = NULL,
          name = "l"
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("l", "l_vec")
        )
        testthat::expect_s4_class(object = out$l, class = "SdiagMatrix")
        testthat::expect_equal(
          object = c(out$l_vec$labels),
          expected = c("l[2,1]", "l[3,1]", "l[3,2]")
        )
        testthat::expect_equal(
          object = dimnames(x = out$l)[[1]],
          expected = paste0("i_", 1:3)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "p = 1 has no free element"),
      code = {
        out <- metaDyn:::.MxHelperSdiagMxMatrix(
          p = 1,
          free_val = NULL,
          values = NULL,
          lbound_val = NULL,
          ubound_val = NULL,
          vec = TRUE,
          row = "a",
          col = "b",
          name = "l"
        )
        testthat::expect_equal(object = names(x = out), expected = "l")
      }
    )
  },
  text = "test-metaDyn-mx-helper-sdiag-mx-matrix"
)
