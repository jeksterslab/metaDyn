## ---- test-metaDyn-mx-helper-relax-bounds-at-bounds
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    .Bound <- function(model, label, what) {
      OpenMx::omxGetParameters(
        model = model,
        free = TRUE,
        fetch = what
      )[[label]]
    }
    testthat::test_that(
      desc = paste(text, "widens actionable bounds by factor"),
      code = {
        fit <- .TestNormalFit(mu_ubound = 0.5)
        out <- metaDyn:::.MxHelperRelaxBoundsAtBounds(fit, factor = 10)
        testthat::expect_equal(
          object = .Bound(out, "mu", "ubound"),
          expected = 5
        )
        out <- metaDyn:::.MxHelperRelaxBoundsAtBounds(
          fit,
          exclude = "mu"
        )
        testthat::expect_equal(
          object = .Bound(out, "mu", "ubound"),
          expected = 0.5
        )
        out <- metaDyn:::.MxHelperRelaxBoundsAtBounds(
          fit,
          allowed_bounds = list(upper = "mu")
        )
        testthat::expect_equal(
          object = .Bound(out, "mu", "ubound"),
          expected = 0.5
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "lower bounds and zero protection"),
      code = {
        model <- OpenMx::omxSetParameters(
          model = .TestNormalFit(),
          labels = "s2",
          values = 1e-3
        )
        out <- metaDyn:::.MxHelperRelaxBoundsAtBounds(model)
        testthat::expect_equal(
          object = .Bound(out, "s2", "lbound"),
          expected = 1e-4
        )
        zero <- OpenMx::omxSetParameters(
          model = model,
          labels = "s2",
          lbound = 0,
          values = 0
        )
        out <- metaDyn:::.MxHelperRelaxBoundsAtBounds(zero)
        testthat::expect_equal(
          object = .Bound(out, "s2", "lbound"),
          expected = 0
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "factor must be greater than one"),
      code = {
        testthat::expect_error(
          object = metaDyn:::.MxHelperRelaxBoundsAtBounds(
            .TestNormalFit(),
            factor = 1
          ),
          regexp = "factor > 1"
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-relax-bounds-at-bounds"
)
