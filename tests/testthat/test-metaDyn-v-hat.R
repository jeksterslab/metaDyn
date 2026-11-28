## ---- test-metaDyn-v-hat
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "same as the univariate method"),
      code = {
        v <- .TestSim(n = 10)$v
        testthat::expect_equal(
          object = metaDyn:::.VHat(v = v, p = 2, n = 10)$v_hat$values,
          expected = metaDyn:::.VHatUnivariate(
            v = v,
            p = 2,
            n = 10
          )$v_hat$values
        )
      }
    )
  },
  text = "test-metaDyn-v-hat"
)
