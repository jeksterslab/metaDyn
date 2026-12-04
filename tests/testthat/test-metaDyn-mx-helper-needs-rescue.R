## ---- test-metaDyn-mx-helper-needs-rescue
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "each criterion"),
      code = {
        testthat::expect_true(
          object = metaDyn:::.MxHelperNeedsRescue(.TestNormalModel())
        )
        fit <- .TestNormalFit()
        testthat::expect_false(object = metaDyn:::.MxHelperNeedsRescue(fit))
        testthat::expect_true(
          object = metaDyn:::.MxHelperNeedsRescue(
            model = fit,
            grad_tol = 0,
            nd_tol = NULL
          )
        )
        bad <- fit
        bad@output$hessian <- -fit@output$hessian
        testthat::expect_true(object = metaDyn:::.MxHelperNeedsRescue(bad))
        bound <- .TestNormalFit(mu_ubound = 0.5)
        testthat::expect_true(object = metaDyn:::.MxHelperNeedsRescue(bound))
        # At a binding bound the gradient is not zero:
        # allowed bounds skip only the bound check.
        testthat::expect_true(
          object = metaDyn:::.MxHelperNeedsRescue(
            bound,
            allowed_bounds = list(upper = "mu")
          )
        )
        testthat::expect_true(
          object = metaDyn:::.MxHelperNeedsRescue(bound, grad_tol = Inf)
        )
        testthat::expect_false(
          object = metaDyn:::.MxHelperNeedsRescue(
            bound,
            grad_tol = Inf,
            allowed_bounds = list(upper = "mu")
          )
        )
        testthat::expect_true(
          object = metaDyn:::.MxHelperNeedsRescue(
            bound,
            allowed_bounds = list(upper = "unknown")
          )
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-needs-rescue"
)
