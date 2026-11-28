## ---- helper-metaDyn-sim
# Shared by the unit tests:
# small simulated data (no model fit) and a cache of small fits.

# Simulate person-level estimates y, sampling covariances v,
# covariates x, and distal outcomes z.
.TestSim <- function(n = 30,
                     seed = 42,
                     random = TRUE,
                     covariate = FALSE,
                     distal = FALSE) {
  set.seed(seed = seed)
  p <- 2
  alpha <- c(0.3, -0.2)
  tau_sqr <- matrix(data = c(0.05, 0.01, 0.01, 0.04), nrow = 2)
  if (!random) {
    tau_sqr <- 0 * tau_sqr
  }
  gamma <- matrix(data = c(0.2, 0.1), nrow = 2)
  kappa <- 0.5
  phi <- matrix(data = c(0.4, -0.3), nrow = 1)
  omega <- matrix(data = 0.2, nrow = 1)
  psi <- matrix(data = 0.3, nrow = 1)
  v_hat <- matrix(data = c(0.02, 0.005, 0.005, 0.03), nrow = 2)
  chol_tau <- if (random) {
    t(x = chol(x = tau_sqr))
  } else {
    0 * diag(x = p)
  }
  x <- y <- v <- z <- vector(mode = "list", length = n)
  for (i in seq_len(length.out = n)) {
    v[[i]] <- stats::cov(
      x = matrix(
        data = stats::rnorm(n = 100 * p),
        ncol = p
      ) %*% chol(x = v_hat)
    )
    x_i <- stats::rnorm(n = 1)
    eta_i <- alpha + c(chol_tau %*% stats::rnorm(n = p))
    if (covariate) {
      eta_i <- eta_i + c(gamma %*% x_i)
    }
    y[[i]] <- eta_i + c(t(x = chol(x = v[[i]])) %*% stats::rnorm(n = p))
    z_i <- kappa + c(phi %*% eta_i) + stats::rnorm(n = 1, sd = sqrt(x = psi))
    if (covariate) {
      z_i <- z_i + c(omega %*% x_i)
    }
    x[[i]] <- x_i
    z[[i]] <- z_i
  }
  list(
    y = y,
    v = v,
    x = if (covariate) {
      x
    } else {
      NULL
    },
    z = if (distal) {
      z
    } else {
      NULL
    },
    alpha = alpha,
    tau_sqr = tau_sqr,
    gamma = gamma,
    kappa = kappa,
    phi = phi,
    omega = omega,
    psi = psi
  )
}

# Small fits, computed once per test session.
.test_fit_cache <- new.env(parent = emptyenv())

.test_designs <- c(
  "random",
  "fixed",
  "random_diag",
  "covariate",
  "covariate_stochastic",
  "distal",
  "distal_covariate",
  "distal_stochastic"
)

.TestFit <- function(design = .test_designs,
                     robust = FALSE) {
  design <- match.arg(arg = design, choices = .test_designs)
  key <- paste0(design, if (robust) {
    "_robust"
  } else {
    ""
  })
  if (is.null(x = .test_fit_cache[[key]])) {
    sim <- switch(EXPR = design,
      random = .TestSim(),
      fixed = .TestSim(random = FALSE),
      random_diag = .TestSim(),
      covariate = .TestSim(covariate = TRUE),
      covariate_stochastic = .TestSim(covariate = TRUE),
      distal = .TestSim(distal = TRUE),
      distal_covariate = .TestSim(covariate = TRUE, distal = TRUE),
      distal_stochastic = .TestSim(covariate = TRUE, distal = TRUE)
    )
    fit <- suppressMessages(
      expr = metaDyn::Meta(
        y = sim$y,
        v = sim$v,
        x = sim$x,
        z = sim$z,
        random = design != "fixed",
        tau_sqr_diag = design == "random_diag",
        fixed_x = !(design %in% c("covariate_stochastic", "distal_stochastic")),
        robust = robust,
        seed = 42,
        silent = TRUE
      )
    )
    .test_fit_cache[[key]] <- fit
  }
  .test_fit_cache[[key]]
}

# A small OpenMx model with fixed matrices and the given algebras,
# for evaluating algebras at known values.
.TestEvalModel <- function(matrices) {
  mats <- lapply(
    X = names(x = matrices),
    FUN = function(name) {
      value <- as.matrix(x = matrices[[name]])
      OpenMx::mxMatrix(
        type = "Full",
        nrow = nrow(x = value),
        ncol = ncol(x = value),
        values = value,
        free = FALSE,
        name = name
      )
    }
  )
  mats
}

.TestEval <- function(algebras,
                      matrices,
                      name) {
  model <- do.call(
    what = OpenMx::mxModel,
    args = c(
      list(model = "TestEval"),
      .TestEvalModel(matrices = matrices),
      algebras
    )
  )
  unname(
    obj = OpenMx::mxEvalByName(
      name = name,
      model = model,
      compute = TRUE
    )
  )
}

# A two-parameter normal model (mean mu, variance s2),
# optionally with an upper bound on mu that binds (the data mean is 1).
.TestNormalModel <- function(mu_ubound = NA,
                             seed = 42) {
  set.seed(seed = seed)
  data <- data.frame(
    y = stats::rnorm(n = 50, mean = 1, sd = 2)
  )
  OpenMx::mxModel(
    model = "normal",
    OpenMx::mxMatrix(
      type = "Full",
      nrow = 1,
      ncol = 1,
      free = TRUE,
      values = 0,
      labels = "mu",
      ubound = mu_ubound,
      name = "M"
    ),
    OpenMx::mxMatrix(
      type = "Full",
      nrow = 1,
      ncol = 1,
      free = TRUE,
      values = 1,
      labels = "s2",
      lbound = 1e-3,
      ubound = 100,
      name = "S"
    ),
    OpenMx::mxExpectationNormal(
      covariance = "S",
      means = "M",
      dimnames = "y"
    ),
    OpenMx::mxFitFunctionML(),
    OpenMx::mxData(
      observed = data,
      type = "raw"
    )
  )
}

.TestNormalFit <- function(mu_ubound = NA) {
  key <- paste0("normal_", mu_ubound)
  if (is.null(x = .test_fit_cache[[key]])) {
    fit <- suppressWarnings(
      expr = OpenMx::mxRun(
        model = .TestNormalModel(mu_ubound = mu_ubound),
        silent = TRUE
      )
    )
    .test_fit_cache[[key]] <- fit
  }
  .test_fit_cache[[key]]
}
