## ---- test-metaDyn-converged
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "logical, proportion, and old objects"),
      code = {
        fit <- .TestFit(design = "random")
        testthat::expect_true(object = metaDyn::converged(object = fit))
        testthat::expect_equal(
          object = metaDyn::converged(object = fit, prop = TRUE),
          expected = 1
        )
        fit$converged <- FALSE
        testthat::expect_false(object = metaDyn::converged(object = fit))
        testthat::expect_equal(
          object = metaDyn::converged(object = fit, prop = TRUE),
          expected = 0
        )
        fit$converged <- NULL
        testthat::expect_true(
          object = is.na(x = metaDyn::converged(object = fit))
        )
      }
    )
  },
  text = "test-metaDyn-converged"
)
