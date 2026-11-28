## ---- test-metaDyn-meta-psi-diag
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "components and default identity start"),
      code = {
        out <- metaDyn:::.MetaPsiDiag(
          r = 2,
          idx = 1:2,
          psi_d_free = NULL,
          psi_d_values = NULL,
          psi_d_lbound = -30,
          psi_d_ubound = 650,
          psi_d_equal = FALSE
        )
        testthat::expect_true(
          object = all(
            c("psi", "psi_d", "psi_vech", "psi_vec") %in% names(x = out)
          )
        )
        testthat::expect_equal(
          object = "psi_l" %in% names(x = out),
          expected = FALSE
        )
        model <- do.call(
          what = OpenMx::mxModel,
          args = c(list(model = "m"), unname(obj = out))
        )
        testthat::expect_equal(
          object = unname(
            obj = OpenMx::mxEvalByName(
              name = "psi",
              model = model,
              compute = TRUE
            )
          ),
          expected = diag(x = 1 + 1e-8, nrow = 2),
          tolerance = 1e-8
        )
      }
    )
  },
  text = "test-metaDyn-meta-psi-diag"
)
