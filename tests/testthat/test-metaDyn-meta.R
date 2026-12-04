## ---- test-metaDyn-meta
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "output structure"),
      code = {
        fit <- .TestFit(design = "random")
        testthat::expect_s3_class(object = fit, class = "metadynmeta")
        testthat::expect_equal(
          object = names(x = fit),
          expected = c(
            "call", "args", "fun", "output", "robust",
            "converged", "criterion", "v_adjusted", "parameters",
            "tau_sqr_boundary", "admissible"
          )
        )
        testthat::expect_equal(object = fit$fun, expected = "Meta")
        testthat::expect_s4_class(object = fit$output, class = "MxModel")
        testthat::expect_null(object = fit$robust)
        testthat::expect_true(object = fit$converged)
        testthat::expect_true(
          object = fit$criterion %in% c("gradient", "newton")
        )
        testthat::expect_equal(
          object = fit$v_adjusted,
          expected = rep(x = FALSE, 30)
        )
        testthat::expect_equal(object = fit$args$p, expected = 2)
        testthat::expect_equal(object = fit$args$n, expected = 30)
      }
    )
    testthat::test_that(
      desc = paste(text, "fixed effect equals generalized least squares"),
      code = {
        fit <- .TestFit(design = "fixed")
        sim <- .TestSim(random = FALSE)
        w <- lapply(X = sim$v, FUN = solve)
        cov_alpha <- solve(a = Reduce(f = `+`, x = w))
        alpha <- cov_alpha %*% Reduce(
          f = `+`,
          x = Map(f = function(w_i, y_i) {
            w_i %*% y_i
          }, w, sim$y)
        )
        est <- metaDyn::extract(object = fit, what = "alpha")
        testthat::expect_equal(
          object = c(est),
          expected = c(alpha),
          tolerance = 1e-5
        )
        se <- sqrt(x = diag(x = stats::vcov(object = fit)))
        testthat::expect_equal(
          object = unname(obj = se),
          expected = sqrt(x = diag(x = cov_alpha)),
          tolerance = 1e-3
        )
        testthat::expect_null(
          object = metaDyn::extract(object = fit, what = "tau_sqr")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "random effects agree with metaSEM"),
      code = {
        testthat::skip_if_not_installed(pkg = "metaSEM")
        fit <- .TestFit(design = "random")
        sim <- .TestSim()
        y_mat <- do.call(what = rbind, args = sim$y)
        v_mat <- do.call(
          what = rbind,
          args = lapply(X = sim$v, FUN = metaDyn:::.Vech)
        )
        ref <- suppressMessages(
          expr = metaSEM::meta(y = y_mat, v = v_mat, silent = TRUE)
        )
        ref_coef <- stats::coef(object = ref)
        testthat::expect_equal(
          object = c(metaDyn::extract(object = fit, what = "alpha")),
          expected = unname(obj = ref_coef[c("Intercept1", "Intercept2")]),
          tolerance = 1e-3
        )
        ref_tau <- metaSEM::VarCorr(x = ref)
        testthat::expect_equal(
          object = unname(
            obj = metaDyn::extract(object = fit, what = "tau_sqr")
          ),
          expected = unname(obj = ref_tau),
          tolerance = 1e-3
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "designs with covariates and outcomes"),
      code = {
        designs <- c(
          "random_diag", "covariate", "covariate_stochastic",
          "distal", "distal_covariate"
        )
        for (design in designs) {
          fit <- .TestFit(design = design)
          testthat::expect_s3_class(object = fit, class = "metadynmeta")
          testthat::expect_true(object = is.finite(x = fit$output$output$fit))
        }
        testthat::expect_equal(
          object = dim(
            x = metaDyn::extract(
              object = .TestFit(design = "covariate"),
              what = "gamma"
            )
          ),
          expected = c(2, 1)
        )
        testthat::expect_equal(
          object = dim(
            x = metaDyn::extract(
              object = .TestFit(design = "distal_covariate"),
              what = "phi"
            )
          ),
          expected = c(1, 2)
        )
        tau <- metaDyn::extract(
          object = .TestFit(design = "random_diag"),
          what = "tau_sqr"
        )
        testthat::expect_equal(object = tau[1, 2], expected = 0)
      }
    )
    testthat::test_that(
      desc = paste(text, "distal outcomes with stochastic covariates"),
      code = {
        testthat::skip_on_cran()
        fit <- .TestFit(design = "distal_stochastic")
        mx_names <- c(
          names(x = fit$output$algebras),
          names(x = fit$output$matrices)
        )
        testthat::expect_true(
          object = all(c("mu_x", "sigma_x", "indirect") %in% mx_names)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "v_adjusted, check_estimates, robust, seed"),
      code = {
        sim <- .TestSim(n = 20)
        sim$v[[3]] <- matrix(data = 0.02, nrow = 2, ncol = 2)
        set.seed(seed = 7)
        before <- stats::runif(n = 1)
        set.seed(seed = 7)
        # the replaced matrix is ill-conditioned: OpenMx may warn
        fit <- suppressWarnings(
          expr = metaDyn::Meta(
            y = sim$y,
            v = sim$v,
            random = FALSE,
            robust = TRUE,
            seed = 42,
            silent = TRUE
          )
        )
        testthat::expect_identical(
          object = stats::runif(n = 1),
          expected = before
        )
        testthat::expect_equal(
          object = which(x = fit$v_adjusted),
          expected = 3L
        )
        testthat::expect_false(object = is.null(x = fit$robust))
        sim$v[[3]] <- diag(x = 0.02, nrow = 2)
        fit <- metaDyn::Meta(
          y = sim$y,
          v = sim$v,
          random = FALSE,
          check_estimates = FALSE,
          silent = TRUE
        )
        testthat::expect_false(object = any(fit$v_adjusted))
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        sim <- .TestSim(n = 10, covariate = TRUE)
        sim$x[[2]] <- NA_real_
        testthat::expect_error(
          object = metaDyn::Meta(y = sim$y, v = sim$v, x = sim$x),
          regexp = "missing values in x"
        )
        testthat::expect_error(
          object = metaDyn::Meta(y = sim$y, v = sim$v[-1]),
          regexp = "same length as `y`"
        )
        testthat::expect_error(
          object = metaDyn::Meta(
            y = sim$y,
            v = sim$v,
            alpha_free = c(TRUE, FALSE)
          ),
          regexp = "alpha_values"
        )
      }
    )
  },
  text = "test-metaDyn-meta"
)
