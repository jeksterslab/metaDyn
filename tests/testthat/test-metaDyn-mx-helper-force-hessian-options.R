## ---- test-metaDyn-mx-helper-force-hessian-options
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "sets both Hessian options"),
      code = {
        model <- OpenMx::mxModel(
          model = "m",
          OpenMx::mxMatrix(
            type = "Full",
            nrow = 1,
            ncol = 1,
            values = 1,
            name = "a"
          )
        )
        out <- metaDyn:::.MxHelperForceHessianOptions(model)
        testthat::expect_equal(
          object = out@options[["Calculate Hessian"]],
          expected = "Yes"
        )
        testthat::expect_equal(
          object = out@options[["Hessian"]],
          expected = "Yes"
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-force-hessian-options"
)
