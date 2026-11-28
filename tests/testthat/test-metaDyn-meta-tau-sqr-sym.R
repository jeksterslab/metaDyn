## ---- test-metaDyn-meta-tau-sqr-sym
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "components and default identity start"),
      code = {
        out <- metaDyn:::.MetaTauSqrSym(
          p = 2,
          idx = 1:2,
          tau_sqr_d_free = NULL,
          tau_sqr_d_values = NULL,
          tau_sqr_d_lbound = -30,
          tau_sqr_d_ubound = 650,
          tau_sqr_l_free = NULL,
          tau_sqr_l_values = NULL,
          tau_sqr_l_lbound = NULL,
          tau_sqr_l_ubound = NULL,
          tau_sqr_d_equal = FALSE
        )
        testthat::expect_true(
          object = all(
            c("tau_sqr", "tau_sqr_d", "tau_sqr_vech", "tau_sqr_vec") %in%
              names(x = out)
          )
        )
        testthat::expect_equal(
          object = "tau_sqr_l" %in% names(x = out),
          expected = TRUE
        )
        model <- do.call(
          what = OpenMx::mxModel,
          args = c(list(model = "m"), unname(obj = out))
        )
        testthat::expect_equal(
          object = unname(
            obj = OpenMx::mxEvalByName(
              name = "tau_sqr",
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
  text = "test-metaDyn-meta-tau-sqr-sym"
)
