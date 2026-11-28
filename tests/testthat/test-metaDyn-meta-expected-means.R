## ---- test-metaDyn-meta-expected-means
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    alpha <- matrix(data = c(0.3, -0.2), nrow = 2)
    gamma <- matrix(data = c(0.2, 0.1), nrow = 2)
    x <- matrix(data = 1.5)
    mu_x <- matrix(data = -0.5)
    kappa <- matrix(data = 0.5)
    phi <- matrix(data = c(0.4, -0.3), nrow = 1)
    omega <- matrix(data = 0.2)
    mats <- list(
      alpha = alpha,
      gamma = gamma,
      x = x,
      mu_x = mu_x,
      kappa = kappa,
      phi = phi,
      omega = omega
    )
    ynames <- c("y1", "y2")
    for (covariate in c(TRUE, FALSE)) {
      for (distal in c(TRUE, FALSE)) {
        for (fixed_x in c(TRUE, FALSE)) {
          testthat::test_that(
            desc = paste(
              text,
              "covariate", covariate,
              "distal", distal,
              "fixed_x", fixed_x
            ),
            code = {
              algebras <- metaDyn:::.MetaExpectedMeans(
                covariate = covariate,
                distal = distal,
                fixed_x = fixed_x,
                xnames = if (covariate) {
                  "x1"
                } else {
                  NULL
                },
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
                name = "expected_mean"
              )
              x_used <- if (fixed_x) {
                x
              } else {
                mu_x
              }
              mean_y <- alpha
              if (covariate) {
                mean_y <- alpha + gamma %*% x_used
              }
              expected <- t(x = mean_y)
              if (distal) {
                mean_z <- kappa + phi %*% mean_y
                if (covariate) {
                  mean_z <- mean_z + omega %*% x_used
                }
                expected <- cbind(t(x = mean_z), expected)
              }
              if (covariate && !fixed_x) {
                expected <- cbind(expected, t(x = mu_x))
              }
              testthat::expect_equal(
                object = out,
                expected = unname(obj = expected)
              )
            }
          )
        }
      }
    }
  },
  text = "test-metaDyn-meta-expected-means"
)
