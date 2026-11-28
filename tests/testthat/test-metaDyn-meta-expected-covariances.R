## ---- test-metaDyn-meta-expected-covariances
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    # Known values: p = 2 effects, m = 1 covariate, r = 1 outcome.
    tau_sqr <- matrix(data = c(0.05, 0.01, 0.01, 0.04), nrow = 2)
    v <- matrix(data = c(0.02, 0.005, 0.005, 0.03), nrow = 2)
    gamma <- matrix(data = c(0.2, 0.1), nrow = 2)
    sigma_x <- matrix(data = 1.5)
    phi <- matrix(data = c(0.4, -0.3), nrow = 1)
    omega <- matrix(data = 0.2)
    psi <- matrix(data = 0.3)
    mats <- list(
      tau_sqr = tau_sqr,
      v = v,
      gamma = gamma,
      sigma_x = sigma_x,
      phi = phi,
      omega = omega,
      psi = psi
    )
    # Independent derivation: (z, y, x) = A (x, u, e, d), where
    # eta = gamma x + u, y = eta + e, z = phi eta + omega x + d.
    .Implied <- function(random, distal, stochastic_x) {
      t2 <- if (random) {
        tau_sqr
      } else {
        0 * tau_sqr
      }
      sigma <- as.matrix(
        x = Matrix::bdiag(sigma_x, t2, v, psi)
      )
      zero <- matrix(data = 0, nrow = 2, ncol = 1)
      a_y <- cbind(gamma, diag(x = 2), diag(x = 2), zero)
      a_x <- cbind(1, matrix(data = 0, nrow = 1, ncol = 4), 0)
      a_z <- cbind(
        phi %*% gamma + omega,
        phi,
        matrix(data = 0, nrow = 1, ncol = 2),
        1
      )
      if (!stochastic_x) {
        # x fixed: conditional covariance, x has no variance
        sigma[1, 1] <- 0
      }
      a <- a_y
      if (distal) {
        a <- rbind(a_z, a)
      }
      if (stochastic_x) {
        a <- rbind(a, a_x)
      }
      a %*% sigma %*% t(x = a)
    }
    ynames <- c("y1", "y2")
    for (random in c(TRUE, FALSE)) {
      for (distal in c(TRUE, FALSE)) {
        for (fixed_x in c(TRUE, FALSE)) {
          testthat::test_that(
            desc = paste(
              text,
              "random", random,
              "distal", distal,
              "fixed_x", fixed_x
            ),
            code = {
              algebras <- metaDyn:::.MetaExpectedCovariances(
                random = random,
                distal = distal,
                fixed_x = fixed_x,
                xnames = "x1",
                ynames = ynames,
                znames = if (distal) {
                  "z1"
                } else {
                  NULL
                }
              )
              out <- .TestEval(
                algebras = algebras,
                matrices = mats,
                name = "expected_covariance"
              )
              testthat::expect_equal(
                object = out,
                expected = .Implied(
                  random = random,
                  distal = distal,
                  stochastic_x = !fixed_x
                ),
                tolerance = 1e-12
              )
            }
          )
        }
      }
    }
    testthat::test_that(
      desc = paste(text, "no covariates means fixed_x is ignored"),
      code = {
        algebras <- metaDyn:::.MetaExpectedCovariances(
          random = TRUE,
          distal = FALSE,
          fixed_x = FALSE,
          xnames = NULL,
          ynames = ynames,
          znames = NULL
        )
        testthat::expect_equal(
          object = .TestEval(
            algebras = algebras,
            matrices = mats,
            name = "expected_covariance"
          ),
          expected = tau_sqr + v
        )
      }
    )
  },
  text = "test-metaDyn-meta-expected-covariances"
)
