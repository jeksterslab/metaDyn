## ---- test-metaDyn-meta-model
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    par_names <- c(
      outer(
        X = c(
          "alpha", "tau_sqr_d", "tau_sqr_l", "mu_x", "sigma_x_d",
          "sigma_x_l", "gamma", "kappa", "phi", "omega", "psi_d", "psi_l"
        ),
        Y = c("_free", "_values", "_lbound", "_ubound"),
        FUN = paste0
      )
    )
    null_args <- stats::setNames(
      object = vector(mode = "list", length = length(x = par_names)),
      nm = par_names
    )
    .Model <- function(covariate, distal, fixed_x, random = TRUE) {
      sim <- .TestSim(n = 10, covariate = covariate, distal = distal)
      do.call(
        what = metaDyn:::.MetaModel,
        args = c(
          list(
            y = sim$y,
            v = sim$v,
            x = sim$x,
            z = sim$z,
            p = 2,
            m = if (covariate) {
              1
            } else {
              NULL
            },
            r = if (distal) {
              1
            } else {
              NULL
            },
            n = 10,
            random = random,
            covariate = covariate,
            distal = distal,
            fixed_x = fixed_x,
            tau_sqr_diag = FALSE,
            psi_diag = FALSE,
            alpha = 0.05
          ),
          null_args
        )
      )
    }
    testthat::test_that(
      desc = paste(text, "data columns and expectation dimnames"),
      code = {
        model <- .Model(covariate = TRUE, distal = TRUE, fixed_x = FALSE)
        testthat::expect_s4_class(object = model, class = "MxModel")
        testthat::expect_equal(
          object = names(x = model$data$observed),
          expected = c("z1", "y1", "y2", "v11", "v21", "v22", "x1")
        )
        testthat::expect_equal(
          object = model$expectation$dims,
          expected = c("z1", "y1", "y2", "x1")
        )
        model <- .Model(covariate = TRUE, distal = FALSE, fixed_x = TRUE)
        testthat::expect_equal(
          object = model$expectation$dims,
          expected = c("y1", "y2")
        )
        testthat::expect_equal(object = c(model$x$labels), expected = "data.x1")
        model <- .Model(
          covariate = FALSE,
          distal = FALSE,
          fixed_x = TRUE,
          random = FALSE
        )
        testthat::expect_null(object = model$tau_sqr)
      }
    )
    testthat::test_that(
      desc = paste(text, "the model runs at its starting values"),
      code = {
        model <- .Model(covariate = TRUE, distal = TRUE, fixed_x = TRUE)
        out <- OpenMx::mxRun(
          model = OpenMx::mxModel(
            model = model,
            OpenMx::mxComputeOnce(from = "fitfunction", what = "fit")
          ),
          silent = TRUE
        )
        testthat::expect_true(object = is.finite(x = out$output$fit))
      }
    )
  },
  text = "test-metaDyn-meta-model"
)
