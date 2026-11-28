## ---- test-metaDyn-mx-helper-at-bounds
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "interior and bound solutions"),
      code = {
        out <- metaDyn:::.MxHelperAtBounds(.TestNormalFit())
        testthat::expect_false(object = out$any)
        testthat::expect_false(object = out$actionable)
        fit <- .TestNormalFit(mu_ubound = 0.5)
        out <- metaDyn:::.MxHelperAtBounds(fit)
        testthat::expect_true(object = out$any)
        testthat::expect_true(object = out$actionable)
        testthat::expect_true(object = out$at_ub[["mu"]])
        testthat::expect_false(object = out$at_lb[["mu"]])
      }
    )
    testthat::test_that(
      desc = paste(text, "allowed bounds are visible but not actionable"),
      code = {
        fit <- .TestNormalFit(mu_ubound = 0.5)
        out <- metaDyn:::.MxHelperAtBounds(
          fit,
          allowed_bounds = list(upper = "mu")
        )
        testthat::expect_true(object = out$any)
        testthat::expect_false(object = out$actionable)
        out <- metaDyn:::.MxHelperAtBounds(
          fit,
          allowed_bounds = list(lower = "s2")
        )
        testthat::expect_true(object = out$actionable)
      }
    )
    testthat::test_that(
      desc = paste(text, "invalid allowed bounds"),
      code = {
        fit <- .TestNormalFit()
        testthat::expect_error(
          object = metaDyn:::.MxHelperAtBounds(fit, allowed_bounds = "mu"),
          regexp = "must be NULL or a list"
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperAtBounds(
            fit,
            allowed_bounds = list(side = "mu")
          ),
          regexp = "may only contain"
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperAtBounds(
            fit,
            allowed_bounds = list(lower = 1)
          ),
          regexp = "lower must be"
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperAtBounds(
            fit,
            allowed_bounds = list(upper = NA)
          ),
          regexp = "upper must be"
        )
        testthat::expect_error(
          object = metaDyn:::.MxHelperAtBounds(
            fit,
            allowed_bounds = list(lower = "b")
          ),
          regexp = "Unknown parameter"
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-at-bounds"
)
