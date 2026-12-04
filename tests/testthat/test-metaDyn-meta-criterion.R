## ---- test-metaDyn-meta-criterion
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "NA when not converged"),
      code = {
        model <- OpenMx::mxModel(name = "m")
        testthat::expect_identical(
          object = .MetaCriterion(
            model = model,
            converged = FALSE,
            grad_tol = 1e-2,
            nd_tol = 1e-4
          ),
          expected = NA_character_
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "NA when the fit has no output"),
      code = {
        model <- OpenMx::mxModel(name = "m")
        testthat::expect_identical(
          object = .MetaCriterion(
            model = model,
            converged = TRUE,
            grad_tol = 1e-2,
            nd_tol = 1e-4
          ),
          expected = NA_character_
        )
      }
    )
  },
  text = "test-metaDyn-meta-criterion"
)
