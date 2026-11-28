## ---- test-metaDyn-meta-boundary
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    .Model <- function(tau_sqr) {
      do.call(
        what = OpenMx::mxModel,
        args = c(
          list(model = "TestBoundary"),
          .TestEvalModel(matrices = list(tau_sqr = tau_sqr))
        )
      )
    }
    testthat::test_that(
      desc = paste(text, "fixed-effect and random-effects fits"),
      code = {
        testthat::expect_null(
          object = .TestFit(design = "fixed")$tau_sqr_boundary
        )
        out <- .TestFit(design = "random")$tau_sqr_boundary
        testthat::expect_named(
          object = out,
          expected = c("eigen_min", "near_singular", "near_zero")
        )
        testthat::expect_named(object = out$near_zero, expected = c("y1", "y2"))
        testthat::expect_type(object = out$near_singular, type = "logical")
      }
    )
    testthat::test_that(
      desc = paste(text, "near-zero and near-singular tau_sqr"),
      code = {
        out <- metaDyn:::.MetaBoundary(
          .Model(diag(x = c(1e-9, 1)))
        )
        testthat::expect_true(object = out$near_singular)
        testthat::expect_equal(
          object = unname(obj = out$near_zero),
          expected = c(TRUE, FALSE)
        )
        testthat::expect_named(object = out$near_zero, expected = c("y1", "y2"))
        testthat::expect_equal(object = out$eigen_min, expected = 1e-9)
        # singular with no variance near zero
        out <- metaDyn:::.MetaBoundary(
          .Model(matrix(data = 1, nrow = 2, ncol = 2))
        )
        testthat::expect_true(object = out$near_singular)
        testthat::expect_false(object = any(out$near_zero))
        # interior
        out <- metaDyn:::.MetaBoundary(
          .Model(diag(x = c(0.5, 1)))
        )
        testthat::expect_false(object = out$near_singular)
        testthat::expect_false(object = any(out$near_zero))
        # at the thresholds
        out <- metaDyn:::.MetaBoundary(
          .Model(diag(x = c(1e-6, 1)))
        )
        testthat::expect_true(object = out$near_zero[1])
        testthat::expect_false(object = out$near_singular)
      }
    )
    testthat::test_that(
      desc = paste(text, "the note"),
      code = {
        fit <- .TestFit(design = "random")
        fit$tau_sqr_boundary <- list(
          eigen_min = 1e-9,
          near_singular = TRUE,
          near_zero = c(y1 = TRUE, y2 = FALSE)
        )
        notes <- metaDyn:::.MetaNotes(fit)
        testthat::expect_match(
          object = notes,
          regexp = "variances near zero: y1\\).*not valid tests",
          all = FALSE
        )
        fit$tau_sqr_boundary$near_zero[] <- FALSE
        notes <- metaDyn:::.MetaNotes(fit)
        testthat::expect_match(
          object = notes,
          regexp = "smallest eigenvalue 1e-09\\)",
          all = FALSE
        )
      }
    )
  },
  text = "test-metaDyn-meta-boundary"
)
