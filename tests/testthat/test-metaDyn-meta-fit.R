## ---- test-metaDyn-meta-fit
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(
        text,
        "returns the model and convergence; restores the seed"
      ),
      code = {
        sim <- .TestSim(n = 15)
        args <- c(
          list(
            y = sim$y,
            v = sim$v,
            x = NULL,
            z = NULL,
            p = 2,
            m = NULL,
            r = NULL,
            n = 15,
            random = TRUE,
            covariate = FALSE,
            distal = FALSE,
            fixed_x = TRUE,
            tau_sqr_diag = FALSE,
            psi_diag = FALSE,
            alpha = 0.05,
            seed = 1,
            tries_explore = 1,
            tries_local = 1,
            max_attempts = 1,
            silent = TRUE,
            ncores = NULL
          ),
          stats::setNames(
            object = vector(mode = "list", length = 48),
            nm = c(
              outer(
                X = c(
                  "alpha", "tau_sqr_d", "tau_sqr_l", "mu_x", "sigma_x_d",
                  "sigma_x_l", "gamma", "kappa", "phi", "omega",
                  "psi_d", "psi_l"
                ),
                Y = c("_free", "_values", "_lbound", "_ubound"),
                FUN = paste0
              )
            )
          )
        )
        threads <- OpenMx::mxOption(key = "Number of Threads")
        set.seed(seed = 3)
        before <- stats::runif(n = 1)
        set.seed(seed = 3)
        out <- suppressMessages(
          expr = do.call(what = metaDyn:::.MetaFit, args = args)
        )
        testthat::expect_identical(
          object = stats::runif(n = 1),
          expected = before
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("model", "converged", "criterion", "estimable")
        )
        testthat::expect_s4_class(object = out$model, class = "MxModel")
        testthat::expect_true(object = out$converged)
        testthat::expect_equal(
          object = OpenMx::mxOption(key = "Number of Threads"),
          expected = threads
        )
      }
    )
  },
  text = "test-metaDyn-meta-fit"
)
