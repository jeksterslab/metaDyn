## ---- test-metaDyn-meta-mx-matrices-parameters
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    args <- list(
      p = 2,
      m = 1,
      r = 1,
      ynames = c("y1", "y2"),
      xnames = "x1",
      znames = "z1",
      tau_sqr_diag = FALSE,
      psi_diag = FALSE
    )
    null_args <- c(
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
      object = vector(mode = "list", length = length(x = null_args)),
      nm = null_args
    )
    .Names <- function(random, covariate, distal, fixed_x) {
      out <- do.call(
        what = metaDyn:::.MetaMxMatricesParameters,
        args = c(
          args,
          null_args,
          list(
            random = random,
            covariate = covariate,
            distal = distal,
            fixed_x = fixed_x
          )
        )
      )
      vapply(
        X = out,
        FUN = function(x) {
          x@name
        },
        FUN.VALUE = character(length = 1)
      )
    }
    testthat::test_that(
      desc = paste(text, "matrices present for each design"),
      code = {
        out <- .Names(FALSE, FALSE, FALSE, TRUE)
        testthat::expect_true(object = "alpha" %in% out)
        testthat::expect_false(
          object = any(c("tau_sqr", "i_sqr", "gamma") %in% out)
        )
        out <- .Names(TRUE, FALSE, FALSE, TRUE)
        testthat::expect_true(object = all(c("tau_sqr", "i_sqr") %in% out))
        out <- .Names(TRUE, TRUE, FALSE, TRUE)
        testthat::expect_true(object = "gamma" %in% out)
        testthat::expect_false(object = any(c("mu_x", "sigma_x") %in% out))
        out <- .Names(TRUE, TRUE, FALSE, FALSE)
        testthat::expect_true(object = all(c("mu_x", "sigma_x") %in% out))
        out <- .Names(TRUE, FALSE, TRUE, TRUE)
        testthat::expect_true(object = all(c("kappa", "phi", "psi") %in% out))
        testthat::expect_false(object = any(c("omega", "indirect") %in% out))
        out <- .Names(TRUE, TRUE, TRUE, TRUE)
        testthat::expect_true(
          object = all(c("omega", "direct", "indirect", "total") %in% out)
        )
      }
    )
  },
  text = "test-metaDyn-meta-mx-matrices-parameters"
)
