## ---- test-metaDyn-meta-check-estimable
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "parameters against observed values"),
      code = {
        # d = p = 2, so n * d = 4
        testthat::expect_no_warning(
          object = out <- metaDyn:::.MetaCheckEstimable(
            k = 4,
            n = 2,
            p = 2,
            m = NULL,
            r = NULL,
            random = FALSE,
            fixed_x = TRUE
          )
        )
        testthat::expect_true(object = out$estimable)
        testthat::expect_equal(object = out$d, expected = 2)
        testthat::expect_length(object = out$reasons, n = 0)
        testthat::expect_warning(
          object = out <- metaDyn:::.MetaCheckEstimable(
            k = 5,
            n = 2,
            p = 2,
            m = NULL,
            r = NULL,
            random = FALSE,
            fixed_x = TRUE
          ),
          regexp = "5 free parameters but only 4 observed values"
        )
        testthat::expect_false(object = out$estimable)
        # distal outcomes and stochastic covariates add to d
        out <- metaDyn:::.MetaCheckEstimable(
          k = 1,
          n = 10,
          p = 2,
          m = 3,
          r = 1,
          random = FALSE,
          fixed_x = FALSE
        )
        testthat::expect_equal(object = out$d, expected = 6)
        out <- metaDyn:::.MetaCheckEstimable(
          k = 1,
          n = 10,
          p = 2,
          m = 3,
          r = 1,
          random = FALSE,
          fixed_x = TRUE
        )
        testthat::expect_equal(object = out$d, expected = 3)
      }
    )
    testthat::test_that(
      desc = paste(text, "units for the between-unit covariance"),
      code = {
        # p plus m is 3
        testthat::expect_warning(
          object = out <- metaDyn:::.MetaCheckEstimable(
            k = 1,
            n = 3,
            p = 2,
            m = 1,
            r = NULL,
            random = TRUE,
            fixed_x = TRUE
          ),
          regexp = "needs more than 3 units"
        )
        testthat::expect_false(object = out$estimable)
        testthat::expect_no_warning(
          object = out <- metaDyn:::.MetaCheckEstimable(
            k = 1,
            n = 4,
            p = 2,
            m = 1,
            r = NULL,
            random = TRUE,
            fixed_x = TRUE
          )
        )
        testthat::expect_true(object = out$estimable)
        # fixed-effect models do not need it
        testthat::expect_no_warning(
          object = metaDyn:::.MetaCheckEstimable(
            k = 1,
            n = 3,
            p = 2,
            m = 1,
            r = NULL,
            random = FALSE,
            fixed_x = TRUE
          )
        )
        # both rules
        testthat::expect_warning(
          object = out <- metaDyn:::.MetaCheckEstimable(
            k = 100,
            n = 2,
            p = 2,
            m = NULL,
            r = NULL,
            random = TRUE,
            fixed_x = TRUE
          ),
          regexp = "observed values.*; the between-unit"
        )
        testthat::expect_length(object = out$reasons, n = 2)
      }
    )
    testthat::test_that(
      desc = paste(text, "the test designs are estimable"),
      code = {
        for (design in .test_designs) {
          fit <- .TestFit(design = design)
          testthat::expect_true(
            object = fit$parameters$estimable,
            label = design
          )
          testthat::expect_equal(
            object = fit$parameters$n,
            expected = 30,
            label = design
          )
        }
      }
    )
  },
  text = "test-metaDyn-meta-check-estimable"
)
