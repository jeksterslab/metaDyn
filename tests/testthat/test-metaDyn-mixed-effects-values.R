## ---- test-metaDyn-mixed-effects
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 alpha,
                 tau_sqr,
                 v_hat,
                 gamma) {
    message(text)
    set.seed(seed = 42)
    testthat::skip_on_cran()
    if (identical(x = Sys.getenv(x = "GITHUB_TEST"), y = "true")) {
      ci <- TRUE
      n <- 2000
      robust <- TRUE
      tol <- 0.50
    } else {
      ci <- FALSE
      n <- 500
      robust <- FALSE
      tol <- 0.50
    }
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        v <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            stats::cov(
              x = MASS::mvrnorm(
                n = 100,
                mu = c(0, 0),
                Sigma = v_hat
              )
            )
          }
        )
        x <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            stats::rnorm(n = 3)
          }
        )
        y <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            epsilon <- MASS::mvrnorm(
              n = 1,
              mu = c(0, 0),
              Sigma = v[[i]]
            )
            upsilon <- MASS::mvrnorm(
              n = 1,
              mu = c(0, 0),
              Sigma = tau_sqr
            )
            c(
              alpha + gamma %*% x[[i]] + upsilon + epsilon
            )
          }
        )
        fit <- Meta(
          y = y,
          v = v,
          x = x,
          random = TRUE,
          fixed_x = TRUE,
          robust = robust,
          seed = 42
        )
        if (ci) {
          print(x = fit)
          stats::vcov(object = fit)
          summary(object = fit)
          print(x = summary(object = fit))
          stats::confint(object = fit)
          extract(object = fit)
          stats::vcov(object = fit, robust = TRUE)
          stats::confint(object = fit, robust = TRUE, ci_type = "mc")
          summary(object = fit, robust = TRUE, ci_type = "mc")
        }
        coefs <- stats::coef(object = fit)
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs[grep(pattern = "^alpha", x = names(x = coefs))],
                digits = 0
              ) - alpha
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = c(OpenMx::mxEval(expression = alpha, model = fit$output)),
                digits = 0
              ) - alpha
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs[grep(pattern = "^gamma", x = names(x = coefs))],
                digits = 1
              ) - c(gamma)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = gamma, model = fit$output),
                digits = 1
              ) - gamma
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = tau_sqr, model = fit$output),
                digits = 1
              ) - tau_sqr
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = c(
                  OpenMx::mxEval(expression = v_hat, model = fit$output)
                ),
                digits = 1
              ) - c(
                diag(x = v_hat)
              )
            ) <= tol
          )
        )
        if (requireNamespace(package = "metaSEM")) {
          # benchmark with metaSEM
          ldl_tau_sqr <- metaDyn:::.MxHelperLDL(tau_sqr)
          tau_sqr_d <- ldl_tau_sqr$uc_d
          tau_sqr_l <- ldl_tau_sqr$s_l
          fit <- Meta(
            y = y,
            v = v,
            x = x,
            random = TRUE,
            fixed_x = TRUE,
            alpha_free = rep(
              x = TRUE,
              times = length(x = alpha)
            ),
            alpha_values = alpha,
            alpha_lbound = alpha - 10,
            alpha_ubound = alpha + 10,
            tau_sqr_d_free = rep(
              x = TRUE,
              times = length(x = tau_sqr_d)
            ),
            tau_sqr_d_values = tau_sqr_d,
            tau_sqr_d_lbound = -30,
            tau_sqr_d_ubound = 600,
            tau_sqr_l_free = matrix(
              data = TRUE,
              nrow = nrow(x = tau_sqr_l),
              ncol = ncol(x = tau_sqr_l)
            ),
            tau_sqr_l_values = tau_sqr_l,
            tau_sqr_l_lbound = -10,
            tau_sqr_l_ubound = 10,
            gamma_values = gamma,
            gamma_lbound = gamma - 10,
            gamma_ubound = gamma + 10,
            robust = robust,
            seed = 42
          )
          coefs <- stats::coef(object = fit)
          summary_table <- summary(object = fit)
          y <- do.call(what = "rbind", args = y)
          colnames(x = y) <- c("y1", "y2")
          v <- do.call(
            what = "rbind",
            args = lapply(
              X = v,
              FUN = function(x) {
                x[
                  lower.tri(
                    x = x,
                    diag = TRUE
                  )
                ]
              }
            )
          )
          colnames(x = v) <- c("y1y1", "y2y1", "y2y2")
          x <- do.call(what = "rbind", args = x)
          colnames(x = x) <- c("x1", "x2", "x3")
          data <- as.data.frame(
            x = cbind(
              y,
              v,
              x
            )
          )
          metasem <- metaSEM::meta(
            y = cbind(y1, y2),
            v = cbind(y1y1, y2y1, y2y2),
            x = cbind(x1, x2, x3),
            data = data
          )
          coefs_metasem <- stats::coef(object = metasem)
          vcovs_metasem <- stats::vcov(object = metasem)
          summary_table_metasem <- summary(object = metasem)
          testthat::expect_true(
            object = all(
              abs(
                x = coefs[1:2] - coefs_metasem[1:2]
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = c(
                  OpenMx::mxEval(expression = alpha, model = fit$output)
                ) - coefs_metasem[1:2]
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = summary_table[1:11, 1] - coefs_metasem
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = c(
                  OpenMx::mxEval(expression = tau_sqr, model = fit$output)
                )[c(1, 2, 4)] - coefs_metasem[9:11]
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = summary_table[1:11, 2] - sqrt(x = diag(x = vcovs_metasem))
              ) <= 0.001
            )
          )
        }
      }
    )
  },
  text = "test-metaDyn-mixed-effects",
  alpha = rep(x = 0.50, times = 2),
  tau_sqr = 0.50 * diag(x = 2),
  v_hat = 0.10 * diag(x = 2),
  gamma = matrix(
    data = 0.50,
    nrow = 2,
    ncol = 3
  )
)
