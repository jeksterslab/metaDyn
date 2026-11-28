## ---- test-metaDyn-mx-helper-sigma-diag-from-ldl-mx-matrix
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    uc_d <- c(-1, 0.5, 2)
    .Build <- function(d_equal = FALSE,
                       d_values = uc_d,
                       d_free = NULL) {
      metaDyn:::.MxHelperSigmaDiagFromLDLMxMatrix(
        p = 3,
        name = "s",
        column_name = "s_d",
        d_free = d_free,
        d_values = d_values,
        d_lbound = -30,
        d_ubound = 650,
        d_rows = 1:3,
        d_cols = "s_d",
        d_equal = d_equal
      )
    }
    testthat::test_that(
      desc = paste(text, "components and implied diagonal matrix"),
      code = {
        out <- .Build()
        testthat::expect_equal(
          object = names(x = out),
          expected = c("s_d", "s_d_vec", "s", "s_vech", "s_vec")
        )
        model <- do.call(
          what = OpenMx::mxModel,
          args = c(list(model = "m"), unname(obj = out))
        )
        implied <- OpenMx::mxEvalByName(
          name = "s",
          model = model,
          compute = TRUE
        )
        testthat::expect_equal(
          object = unname(obj = implied),
          expected = diag(x = metaDyn:::.MxHelperSoftplus(uc_d) + 1e-8),
          tolerance = 1e-8
        )
        testthat::expect_equal(
          object = c(out$s_vec$labels),
          expected = c("s[1,1]", "s[2,2]", "s[3,3]")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "equal diagonal, defaults, matrix input, all fixed"),
      code = {
        out <- .Build(d_equal = TRUE)
        testthat::expect_true(object = all(c(out$s_d$labels) == "s_d_eq"))
        out <- .Build(d_values = NULL)
        testthat::expect_equal(
          object = c(out$s_d$values),
          expected = rep(x = log(x = expm1(x = 1)), 3)
        )
        out <- .Build(d_values = diag(x = uc_d))
        testthat::expect_equal(object = c(out$s_d$values), expected = uc_d)
        out <- .Build(d_free = FALSE)
        testthat::expect_equal(
          object = names(x = out),
          expected = c("s_d", "s", "s_vech")
        )
        testthat::expect_error(object = .Build(d_values = 1:2))
      }
    )
  },
  text = "test-metaDyn-mx-helper-sigma-diag-from-ldl-mx-matrix"
)
