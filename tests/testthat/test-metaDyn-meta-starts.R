## ---- test-metaDyn-meta-starts
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    value_names <- c(
      "alpha_values", "mu_x_values", "sigma_x_d_values", "sigma_x_l_values",
      "gamma_values", "kappa_values", "phi_values", "omega_values",
      "tau_sqr_d_values", "tau_sqr_l_values", "psi_d_values", "psi_l_values"
    )
    null_values <- stats::setNames(
      object = vector(mode = "list", length = length(x = value_names)),
      nm = value_names
    )
    .Data <- function(covariate, distal) {
      sim <- .TestSim(n = 40, covariate = covariate, distal = distal)
      metaDyn:::.PrepData(
        y = sim$y,
        v = sim$v,
        x = sim$x,
        z = sim$z,
        ynames = c("y1", "y2"),
        vnames = c("v11", "v21", "v22"),
        xnames = "x1",
        znames = "z1",
        covariate = covariate,
        distal = distal
      )
    }
    .Starts <- function(raw_data,
                        xnames,
                        znames,
                        fixed_x = TRUE,
                        values = null_values) {
      do.call(
        what = metaDyn:::.MetaStarts,
        args = c(
          list(
            raw_data = raw_data,
            fixed_x = fixed_x,
            xnames = xnames,
            ynames = c("y1", "y2"),
            znames = znames
          ),
          values
        )
      )
    }
    testthat::test_that(
      desc = paste(text, "intercept-only starts are means and variances"),
      code = {
        raw <- .Data(FALSE, FALSE)
        out <- .Starts(raw, NULL, NULL)
        testthat::expect_equal(object = names(x = out), expected = value_names)
        testthat::expect_equal(
          object = unname(obj = out$alpha_values),
          expected = unname(obj = colMeans(x = raw[, c("y1", "y2")]))
        )
        tau <- metaDyn:::.MxHelperInvLDL(
          s_l = out$tau_sqr_l_values,
          uc_d = out$tau_sqr_d_values
        )
        testthat::expect_equal(
          object = tau,
          expected = unname(obj = stats::var(x = raw[, c("y1", "y2")])),
          tolerance = 1e-8
        )
        testthat::expect_null(object = out$gamma_values)
      }
    )
    testthat::test_that(
      desc = paste(text, "least squares starts with covariates and outcomes"),
      code = {
        raw <- .Data(TRUE, TRUE)
        out <- .Starts(raw, "x1", "z1", fixed_x = FALSE)
        ols <- stats::lm(formula = cbind(y1, y2) ~ x1, data = raw)
        testthat::expect_equal(
          object = unname(obj = out$alpha_values),
          expected = unname(obj = stats::coef(object = ols)[1, ])
        )
        testthat::expect_equal(
          object = c(out$gamma_values),
          expected = unname(obj = stats::coef(object = ols)[2, ])
        )
        ols_z <- stats::lm(formula = z1 ~ x1 + y1 + y2, data = raw)
        testthat::expect_equal(
          object = c(out$phi_values),
          expected = unname(obj = stats::coef(object = ols_z)[c("y1", "y2")])
        )
        testthat::expect_equal(
          object = c(out$omega_values),
          expected = unname(obj = stats::coef(object = ols_z)["x1"])
        )
        testthat::expect_equal(
          object = unname(obj = out$mu_x_values),
          expected = mean(x = raw$x1)
        )
        testthat::expect_false(object = is.null(x = out$psi_d_values))
      }
    )
    testthat::test_that(
      desc = paste(text, "outcomes without covariates; user values kept"),
      code = {
        raw <- .Data(FALSE, TRUE)
        values <- null_values
        values$alpha_values <- c(9, 9)
        values$phi_values <- matrix(data = c(1, 1), nrow = 1)
        out <- .Starts(raw, NULL, "z1", values = values)
        testthat::expect_equal(object = out$alpha_values, expected = c(9, 9))
        testthat::expect_equal(
          object = out$phi_values,
          expected = matrix(data = c(1, 1), nrow = 1)
        )
        ols_z <- stats::lm(formula = z1 ~ y1 + y2, data = raw)
        testthat::expect_equal(
          object = unname(obj = out$kappa_values),
          expected = unname(obj = stats::coef(object = ols_z)[1])
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "no complete rows gives a message and no starts"),
      code = {
        raw <- .Data(FALSE, TRUE)
        raw$z1 <- NA
        testthat::expect_message(
          object = out <- .Starts(raw, NULL, "z1"),
          regexp = "No complete rows"
        )
        testthat::expect_null(object = out$alpha_values)
      }
    )
  },
  text = "test-metaDyn-meta-starts"
)
