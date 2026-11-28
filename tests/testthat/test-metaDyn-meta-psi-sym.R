## ---- test-metaDyn-meta-psi-sym
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "components and default identity start"),
      code = {
        out <- metaDyn:::.MetaPsiSym(
          r = 2,
          idx = 1:2,
          psi_d_free = NULL,
          psi_d_values = NULL,
          psi_d_lbound = -30,
          psi_d_ubound = 650,
          psi_l_free = NULL,
          psi_l_values = NULL,
          psi_l_lbound = NULL,
          psi_l_ubound = NULL,
          psi_d_equal = FALSE
        )
        testthat::expect_true(
          object = all(
            c("psi", "psi_d", "psi_vech", "psi_vec") %in% names(x = out)
          )
        )
        testthat::expect_equal(
          object = "psi_l" %in% names(x = out),
          expected = TRUE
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
  text = "test-metaDyn-meta-psi-sym"
)
