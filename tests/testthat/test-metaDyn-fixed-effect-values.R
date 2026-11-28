## ---- test-metaDyn-fixed-effect-values
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 n,
                 alpha,
                 v_hat,
                 tol) {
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
        y <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            epsilon <- MASS::mvrnorm(
              n = 1,
              mu = c(0, 0),
              Sigma = v[[i]]
            )
            c(
              alpha + epsilon
            )
          }
        )
        fit <- Meta(
          y = y,
          v = v,
          random = FALSE,
          fixed_x = TRUE,
          alpha_free = rep(
            x = TRUE,
            times = length(x = alpha)
          ),
          alpha_values = alpha,
          alpha_lbound = alpha - 10,
          alpha_ubound = alpha + 10,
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
        vcovs <- stats::vcov(object = fit)
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs,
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
          fit <- Meta(
            y = y,
            v = v,
            random = FALSE,
            fixed_x = TRUE,
            alpha_free = rep(
              x = TRUE,
              times = length(x = alpha)
            ),
            alpha_values = alpha,
            alpha_lbound = alpha - 10,
            alpha_ubound = alpha + 10,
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
          data <- as.data.frame(
            x = cbind(
              y,
              v
            )
          )
          metasem <- metaSEM::meta(
            y = cbind(y1, y2),
            v = cbind(y1y1, y2y1, y2y2),
            data = data,
            RE.constraints = matrix(
              data = 0,
              nrow = 2,
              ncol = 2
            )
          )
          coefs_metasem <- stats::coef(object = metasem)
          vcovs_metasem <- stats::vcov(object = metasem)
          testthat::expect_true(
            object = all(
              abs(
                x = coefs - coefs_metasem
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = c(
                  OpenMx::mxEval(expression = alpha, model = fit$output)
                ) - coefs_metasem
              ) <= 0.001
            )
          )
          testthat::expect_true(
            object = all(
              abs(
                x = vcovs - vcovs_metasem
              ) <= 0.001
            )
          )
        }
      }
    )
  },
  text = "test-metaDyn-fixed-effect-values",
  alpha = rep(x = 0.50, times = 2),
  v_hat = 0.10 * diag(x = 2)
)
