## ---- test-metaDyn-mx-helper-sigma-from-ldl-mx-matrix
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sigma <- matrix(data = c(2, 0.5, 0.3, 0.5, 1, 0.2, 0.3, 0.2, 1.5), nrow = 3)
    ldl <- metaDyn:::.MxHelperLDL(sigma)
    .Build <- function(d_equal = FALSE,
                       d_values = ldl$uc_d,
                       l_values = ldl$s_l) {
      metaDyn:::.MxHelperSigmaFromLDLMxMatrix(
        p = 3,
        name = "s",
        column_name = "s_d",
        sdiag_name = "s_l",
        iden_name = NULL,
        d_free = NULL,
        d_values = d_values,
        d_lbound = -30,
        d_ubound = 650,
        d_rows = 1:3,
        d_cols = "s_d",
        d_equal = d_equal,
        l_free = NULL,
        l_values = l_values,
        l_lbound = NULL,
        l_ubound = NULL,
        l_rows = 1:3,
        l_cols = 1:3
      )
    }
    testthat::test_that(
      desc = paste(text, "components and implied matrix"),
      code = {
        out <- .Build()
        testthat::expect_equal(
          object = names(x = out),
          expected = c(
            "s_l", "s_l_vec", "s_d", "s_d_vec",
            "s_iden", "s", "s_vech", "s_vec"
          )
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
        l <- ldl$s_l + diag(x = 3)
        expected <- l %*% diag(
          x = metaDyn:::.MxHelperSoftplus(ldl$uc_d) + 1e-8
        ) %*% t(x = l)
        testthat::expect_equal(
          object = unname(obj = implied),
          expected = expected,
          tolerance = 1e-8
        )
        testthat::expect_equal(
          object = c(out$s_vec$labels),
          expected = c(
            "s[1,1]", "s[2,1]", "s[3,1]",
            "s[2,2]", "s[3,2]", "s[3,3]"
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "equal diagonal, default and matrix d_values"),
      code = {
        out <- .Build(d_equal = TRUE)
        testthat::expect_true(object = all(c(out$s_d$labels) == "s_d_eq"))
        testthat::expect_true(object = all(out$s_d$values == ldl$uc_d[1]))
        out <- .Build(d_values = NULL)
        testthat::expect_equal(
          object = c(out$s_d$values),
          expected = rep(x = log(x = expm1(x = 1)), 3)
        )
        out <- .Build(d_values = diag(x = ldl$uc_d))
        testthat::expect_equal(object = c(out$s_d$values), expected = ldl$uc_d)
        out <- .Build(d_values = matrix(data = ldl$uc_d, ncol = 1))
        testthat::expect_equal(object = c(out$s_d$values), expected = ldl$uc_d)
        testthat::expect_error(object = .Build(d_values = 1:2))
      }
    )
  },
  text = "test-metaDyn-mx-helper-sigma-from-ldl-mx-matrix"
)
