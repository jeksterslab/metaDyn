## ---- test-metaDyn-meta-psi
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sigma <- matrix(data = c(0.05, 0.01, 0.01, 0.04), nrow = 2)
    ldl <- metaDyn:::.MxHelperLDL(sigma)
    .Build <- function(diag,
                       d_lbound = NULL,
                       d_ubound = NULL) {
      metaDyn:::.MetaPsi(
        r = 2,
        psi_diag = diag,
        psi_d_free = NULL,
        psi_d_values = ldl$uc_d,
        psi_d_lbound = d_lbound,
        psi_d_ubound = d_ubound,
        psi_l_free = NULL,
        psi_l_values = ldl$s_l,
        psi_l_lbound = NULL,
        psi_l_ubound = NULL
      )
    }
    .Eval <- function(out) {
      model <- do.call(
        what = OpenMx::mxModel,
        args = c(list(model = "m"), unname(obj = out))
      )
      unname(
        obj = OpenMx::mxEvalByName(name = "psi", model = model, compute = TRUE)
      )
    }
    testthat::test_that(
      desc = paste(text, "symmetric: implied matrix and default bounds"),
      code = {
        out <- .Build(diag = FALSE)
        testthat::expect_true(object = "psi_l" %in% names(x = out))
        testthat::expect_equal(
          object = .Eval(out),
          expected = sigma + diag(1e-8, 2),
          tolerance = 1e-8
        )
        testthat::expect_equal(
          object = c(out$psi_d$lbound),
          expected = c(-30, -30)
        )
        testthat::expect_equal(
          object = c(out$psi_d$ubound),
          expected = c(650, 650)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "diagonal: off-diagonal is zero; user bounds"),
      code = {
        out <- .Build(diag = TRUE, d_lbound = -5, d_ubound = 5)
        testthat::expect_false(object = "psi_l" %in% names(x = out))
        testthat::expect_equal(
          object = .Eval(out),
          expected = diag(ldl$d + 1e-8),
          tolerance = 1e-8
        )
        testthat::expect_equal(
          object = c(out$psi_d$lbound),
          expected = c(-5, -5)
        )
      }
    )
  },
  text = "test-metaDyn-meta-psi"
)
