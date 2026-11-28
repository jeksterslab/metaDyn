## ---- test-metaDyn-mx-helper-nudge-off-bounds
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "moves actionable parameters inside the bounds"),
      code = {
        fit <- .TestNormalFit(mu_ubound = 0.5)
        out <- metaDyn:::.MxHelperNudgeOffBounds(fit)
        mu <- OpenMx::omxGetParameters(model = out)[["mu"]]
        testthat::expect_lt(object = mu, expected = 0.5)
        testthat::expect_false(
          object = metaDyn:::.MxHelperAtBounds(out)$at_ub[["mu"]]
        )
        same <- metaDyn:::.MxHelperNudgeOffBounds(
          fit,
          allowed_bounds = list(upper = "mu")
        )
        testthat::expect_equal(
          object = OpenMx::omxGetParameters(model = same),
          expected = OpenMx::omxGetParameters(model = fit)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "lower bounds"),
      code = {
        model <- OpenMx::omxSetParameters(
          model = .TestNormalFit(),
          labels = "s2",
          values = 1e-3
        )
        out <- metaDyn:::.MxHelperNudgeOffBounds(model)
        testthat::expect_gt(
          object = OpenMx::omxGetParameters(model = out)[["s2"]],
          expected = 1e-3
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-nudge-off-bounds"
)
