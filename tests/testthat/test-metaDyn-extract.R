## ---- test-metaDyn-extract
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "all, one, and invalid what"),
      code = {
        fit <- .TestFit(design = "random")
        all_out <- metaDyn::extract(object = fit)
        testthat::expect_type(object = all_out, type = "list")
        testthat::expect_equal(
          object = metaDyn::extract(object = fit, what = "tau_sqr"),
          expected = all_out$tau_sqr
        )
        testthat::expect_null(
          object = metaDyn::extract(object = fit, what = "gamma")
        )
        testthat::expect_error(
          object = metaDyn::extract(object = fit, what = c("alpha", "tau_sqr")),
          regexp = "`what` must be one of"
        )
        testthat::expect_error(
          object = metaDyn::extract(object = fit, what = "tau_sqr_l"),
          regexp = "`what` must be one of"
        )
        testthat::expect_error(
          object = metaDyn::extract(object = fit, what = 1),
          regexp = "`what` must be one of"
        )
      }
    )
  },
  text = "test-metaDyn-extract"
)
