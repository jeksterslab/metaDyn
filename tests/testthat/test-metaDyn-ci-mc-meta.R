## ---- test-metaDyn-ci-mc-meta
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "columns, reproducibility, and the seed"),
      code = {
        fit <- .TestFit(design = "random")
        set.seed(seed = 5)
        before <- stats::runif(n = 1)
        set.seed(seed = 5)
        out <- metaDyn:::.CIMCMeta(
          fit,
          alpha = 0.05,
          nrep = 20L,
          seed = 1,
          ncores = NULL
        )
        testthat::expect_identical(
          object = stats::runif(n = 1),
          expected = before
        )
        testthat::expect_equal(
          object = colnames(x = out),
          expected = c("est", "se", "R", "2.5%", "97.5%")
        )
        testthat::expect_equal(
          object = unname(obj = out[, "R"]),
          expected = rep(x = 20, nrow(x = out))
        )
        wald <- metaDyn:::.CIWaldMeta(fit, alpha = 0.05)
        testthat::expect_equal(
          object = rownames(x = out),
          expected = rownames(x = wald)
        )
        testthat::expect_equal(object = out[, "est"], expected = wald[, "est"])
        again <- metaDyn:::.CIMCMeta(
          fit,
          alpha = 0.05,
          nrep = 20L,
          seed = 1,
          ncores = NULL
        )
        testthat::expect_identical(object = out, expected = again)
        testthat::expect_true(object = all(out[, "2.5%"] <= out[, "97.5%"]))
        # heterogeneity draws stay admissible (softplus scale)
        tau_rows <- c("tau_sqr[1,1]", "tau_sqr[2,2]")
        testthat::expect_true(object = all(out[tau_rows, "2.5%"] > 0))
      }
    )
    testthat::test_that(
      desc = paste(text, "effects with covariates and outcomes"),
      code = {
        out <- metaDyn:::.CIMCMeta(
          .TestFit(design = "distal_covariate"),
          alpha = 0.05,
          nrep = 10L,
          seed = 1,
          ncores = 1L
        )
        testthat::expect_true(
          object = any(grepl(pattern = "^ie\\[", x = rownames(x = out)))
        )
        testthat::expect_true(
          object = any(grepl(pattern = "^ie_x1_y1_z1$", x = rownames(x = out)))
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        fit <- .TestFit(design = "random")
        no_targets <- fit
        no_targets$output <- .TestNormalFit()
        testthat::expect_error(
          object = metaDyn:::.CIMCMeta(
            no_targets,
            alpha = 0.05,
            nrep = 5L,
            seed = 1,
            ncores = NULL
          ),
          regexp = "No Monte Carlo confidence interval targets"
        )
        bad_vcov <- fit
        bad_vcov$output@output$vcov[1, 1] <- NA_real_
        testthat::expect_error(
          object = metaDyn:::.CIMCMeta(
            bad_vcov,
            alpha = 0.05,
            nrep = 5L,
            seed = 1,
            ncores = NULL
          ),
          regexp = "non-finite"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "warning for an indefinite parameter covariance"),
      code = {
        fit <- .TestFit(design = "random")
        .Run <- function(object) {
          metaDyn:::.CIMCMeta(
            object,
            alpha = 0.05,
            nrep = 20L,
            seed = 1,
            ncores = NULL
          )
        }
        testthat::expect_no_warning(object = .Run(fit))
        vcov_pars <- fit$output@output$vcov
        ev <- eigen(x = vcov_pars, symmetric = TRUE, only.values = TRUE)$values
        # round-off: smallest eigenvalue -1e-12 times the largest
        round_off <- fit
        round_off$output@output$vcov <- vcov_pars - diag(
          x = min(ev) + 1e-12 * max(ev),
          nrow = nrow(x = vcov_pars)
        )
        testthat::expect_no_warning(object = .Run(round_off))
        indefinite <- fit
        indefinite$output@output$vcov <- vcov_pars - diag(
          x = min(ev) + 1e-2 * max(ev),
          nrow = nrow(x = vcov_pars)
        )
        testthat::expect_warning(
          object = out <- .Run(indefinite),
          regexp = "not positive semidefinite"
        )
        testthat::expect_true(
          object = attr(x = out, which = "mc")$eigen_negative >= 1L
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "the mc attribute reaches summary()"),
      code = {
        fit <- .TestFit(design = "random")
        out <- summary(object = fit, ci_type = "mc", nrep = 20L, seed = 1)
        mc <- attr(x = out, which = "mc")
        testthat::expect_type(object = mc, type = "list")
        testthat::expect_equal(object = mc$draws, expected = 20L)
        testthat::expect_true(
          object = all(
            c(
              "failed_draws",
              "eigen_negative",
              "eigen_min",
              "failed",
              "first_error"
            ) %in% names(x = mc)
          )
        )
      }
    )
  },
  text = "test-metaDyn-ci-mc-meta"
)
