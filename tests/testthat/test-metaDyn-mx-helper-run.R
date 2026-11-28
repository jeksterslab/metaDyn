## ---- test-metaDyn-mx-helper-run
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "non-models, good fits, and unfitted models"),
      code = {
        testthat::expect_null(object = metaDyn:::.MxHelperRun("not a model"))
        fit <- .TestNormalFit()
        testthat::expect_identical(
          object = metaDyn:::.MxHelperRun(fit, silent = TRUE),
          expected = fit
        )
        out <- suppressMessages(
          expr = metaDyn:::.MxHelperRun(.TestNormalModel(), silent = TRUE)
        )
        testthat::expect_s4_class(object = out, class = "MxModel")
        testthat::expect_equal(
          object = OpenMx::omxGetParameters(model = out),
          expected = OpenMx::omxGetParameters(model = fit),
          tolerance = 1e-4
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-run"
)
