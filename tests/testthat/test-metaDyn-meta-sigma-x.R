## ---- test-metaDyn-meta-sigma-x
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "LDL parameterization of sigma_x"),
      code = {
        sigma_x <- matrix(data = c(1.5, 0.3, 0.3, 0.8), nrow = 2)
        ldl <- metaDyn:::.MxHelperLDL(sigma_x)
        out <- metaDyn:::.MetaSigmaX(
          m = 2,
          sigma_x_d_free = NULL,
          sigma_x_d_values = ldl$uc_d,
          sigma_x_d_lbound = NULL,
          sigma_x_d_ubound = NULL,
          sigma_x_l_free = NULL,
          sigma_x_l_values = ldl$s_l,
          sigma_x_l_lbound = NULL,
          sigma_x_l_ubound = NULL
        )
        testthat::expect_true(
          object = all(
            c("sigma_x", "sigma_x_d", "sigma_x_l", "sigma_x_vec") %in%
              names(x = out)
          )
        )
        model <- do.call(
          what = OpenMx::mxModel,
          args = c(list(model = "m"), unname(obj = out))
        )
        testthat::expect_equal(
          object = unname(
            obj = OpenMx::mxEvalByName(
              name = "sigma_x",
              model = model,
              compute = TRUE
            )
          ),
          expected = sigma_x + diag(x = 1e-8, nrow = 2),
          tolerance = 1e-8
        )
      }
    )
  },
  text = "test-metaDyn-meta-sigma-x"
)
