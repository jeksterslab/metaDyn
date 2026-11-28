## ---- test-metaDyn-distal-mixed-effects-null-cov-diag
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 alpha,
                 tau_sqr,
                 v_hat,
                 gamma,
                 kappa,
                 phi,
                 omega,
                 psi) {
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
        eta <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            upsilon <- MASS::mvrnorm(
              n = 1,
              mu = c(0, 0),
              Sigma = tau_sqr
            )
            c(
              alpha + gamma %*% x[[i]] + upsilon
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
              eta[[i]] + epsilon
            )
          }
        )
        z <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            delta <- MASS::mvrnorm(
              n = 1,
              mu = c(0, 0, 0, 0),
              Sigma = psi
            )
            c(
              kappa + phi %*% eta[[i]] + omega %*% x[[i]] + delta
            )
          }
        )
        fit <- Meta(
          y = y,
          v = v,
          x = x,
          z = z,
          tau_sqr_diag = TRUE,
          psi_diag = TRUE,
          random = TRUE,
          fixed_x = TRUE,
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
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs[grep(pattern = "^kappa", x = names(x = coefs))],
                digits = 0
              ) - kappa
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = c(OpenMx::mxEval(expression = kappa, model = fit$output)),
                digits = 0
              ) - kappa
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs[grep(pattern = "^phi", x = names(x = coefs))],
                digits = 0
              ) - c(phi)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = phi, model = fit$output),
                digits = 0
              ) - phi
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = coefs[grep(pattern = "^omega", x = names(x = coefs))],
                digits = 1
              ) - c(omega)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = omega, model = fit$output),
                digits = 1
              ) - omega
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = psi, model = fit$output),
                digits = 1
              ) - psi
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = direct, model = fit$output),
                digits = 2
              ) - omega
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = indirect, model = fit$output),
                digits = 2
              ) - phi %*% gamma
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = round(
                x = OpenMx::mxEval(expression = total, model = fit$output),
                digits = 2
              ) - (phi %*% gamma + omega)
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-metaDyn-distal-mixed-effects-null-cov-diag",
  alpha = rep(x = 0.50, times = 2),
  tau_sqr = 0.50 * diag(x = 2),
  v_hat = 0.10 * diag(x = 2),
  gamma = matrix(
    data = 0.50,
    nrow = 2,
    ncol = 3
  ),
  kappa = rep(x = 0.50, times = 4),
  phi = matrix(
    data = 0.50,
    nrow = 4,
    ncol = 2
  ),
  omega = matrix(
    data = 0.20,
    nrow = 4,
    ncol = 3
  ),
  psi = 0.50 * diag(x = 4)
)
