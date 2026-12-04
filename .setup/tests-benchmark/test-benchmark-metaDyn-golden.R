## ---- test-benchmark-metaDyn-golden
# The current build against the metaDyn 1.0.4.9003 outputs
# (golden-metaDyn-1.0.4.9003-small.Rds, OpenMx 2.23.1): ten designs,
# n = 30, Wald and Monte Carlo (nrep = 200) intervals.
# A refactor must keep the numbers.
# distal_stochastic does not converge (a flat ridge in psi):
# only its flag and -2LL are compared.
# The 1.0.4 outputs (golden-metaDyn-1.0.4-small.Rds) stay as a
# reference: -2LL and estimates of the converged designs to 1e-4
# (the mxHelper of 1.0.4.9001 moves some SEs by about 1e-5).
# METADYN_GOLDEN_WRITE=TRUE writes the 1.0.4.9003 file instead.
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol,
                 tol_ref,
                 version) {
    message(text)
    .GoldenPath <- function(version) {
      rprojroot::is_rstudio_project$find_file(
        ".setup",
        "tests-benchmark",
        paste0("golden-metaDyn-", version, "-small.Rds")
      )
    }
    write <- identical(Sys.getenv("METADYN_GOLDEN_WRITE"), "TRUE")
    reference <- readRDS(.GoldenPath("1.0.4"))
    golden <- if (write) reference else readRDS(.GoldenPath(version))
    not_converged <- "distal_stochastic"
    results <- list()
    OpenMx::mxOption(
      key = "Number of Threads",
      value = 1L
    )
    # person-level estimates y, sampling covariances v,
    # covariates x, and distal outcomes z
    SimDesign <- function(n,
                          seed,
                          random = TRUE,
                          covariate = FALSE,
                          distal = FALSE) {
      set.seed(seed)
      p <- 2
      alpha <- c(0.3, -0.2)
      tau_sqr <- matrix(c(0.05, 0.01, 0.01, 0.04), nrow = 2)
      if (!random) {
        tau_sqr <- 0 * tau_sqr
      }
      gamma <- matrix(c(0.2, 0.1), nrow = 2)
      kappa <- 0.5
      phi <- matrix(c(0.4, -0.3), nrow = 1)
      omega <- matrix(0.2, nrow = 1)
      psi <- matrix(0.3, nrow = 1)
      v_hat <- matrix(c(0.02, 0.005, 0.005, 0.03), nrow = 2)
      chol_tau <- if (random) t(chol(tau_sqr)) else 0 * diag(p)
      x <- y <- v <- z <- vector(mode = "list", length = n)
      for (j in seq_len(n)) {
        v[[j]] <- stats::cov(
          matrix(
            data = stats::rnorm(n = 100 * p),
            ncol = p
          ) %*% chol(v_hat)
        )
        x_j <- stats::rnorm(n = 1)
        eta_j <- alpha + c(chol_tau %*% stats::rnorm(n = p))
        if (covariate) {
          eta_j <- eta_j + c(gamma %*% x_j)
        }
        y[[j]] <- eta_j + c(t(chol(v[[j]])) %*% stats::rnorm(n = p))
        z_j <- kappa + c(phi %*% eta_j) + stats::rnorm(n = 1, sd = sqrt(psi))
        if (covariate) {
          z_j <- z_j + c(omega %*% x_j)
        }
        x[[j]] <- x_j
        z[[j]] <- z_j
      }
      list(
        y = y,
        v = v,
        x = if (covariate) x else NULL,
        z = if (distal) z else NULL
      )
    }
    MaxDiff <- function(a,
                        b) {
      if (is.null(a) && is.null(b)) {
        0
      } else if (
        !identical(dim(a), dim(b)) && !identical(length(a), length(b))
      ) {
        Inf
      } else {
        max(abs(as.numeric(a) - as.numeric(b)), 0, na.rm = TRUE)
      }
    }
    designs <- list(
      fixed = list(sim = list(random = FALSE), fit = list(random = FALSE)),
      random = list(sim = list(), fit = list()),
      random_diag = list(sim = list(), fit = list(tau_sqr_diag = TRUE)),
      random_robust = list(sim = list(), fit = list(robust = TRUE)),
      covariate = list(sim = list(covariate = TRUE), fit = list()),
      covariate_stochastic = list(
        sim = list(covariate = TRUE),
        fit = list(fixed_x = FALSE)
      ),
      distal = list(sim = list(distal = TRUE), fit = list()),
      distal_covariate = list(
        sim = list(covariate = TRUE, distal = TRUE),
        fit = list()
      ),
      distal_stochastic = list(
        sim = list(covariate = TRUE, distal = TRUE),
        fit = list(fixed_x = FALSE)
      ),
      distal_psi_diag = list(
        sim = list(covariate = TRUE, distal = TRUE),
        fit = list(psi_diag = TRUE)
      )
    )
    testthat::test_that(
      paste(text, "designs"),
      {
        testthat::expect_identical(
          names(designs),
          names(golden$results)
        )
      }
    )
    for (j in seq_along(designs)) {
      name <- names(designs)[j]
      design <- designs[[j]]
      data <- do.call(
        what = SimDesign,
        args = c(list(n = golden$n, seed = 1000 + j), design$sim)
      )
      time_fit <- system.time(
        fit <- do.call(
          what = metaDyn::Meta,
          args = c(
            list(
              y = data$y,
              v = data$v,
              x = data$x,
              z = data$z,
              seed = 42,
              silent = TRUE
            ),
            design$fit
          )
        )
      )
      time_wald <- system.time(
        wald <- unclass(suppressWarnings(summary(fit)))[, , drop = FALSE]
      )
      time_mc <- system.time(
        mc <- unclass(
          suppressWarnings(
            summary(fit, ci_type = "mc", nrep = 200L, seed = 1)
          )
        )[, , drop = FALSE]
      )
      new <- list(
        coef = stats::coef(fit),
        se = sqrt(diag(stats::vcov(fit))),
        wald = wald,
        mc = mc,
        minus2ll = fit$output$output$Minus2LogLikelihood
      )
      if (write) {
        results[[name]] <- c(
          new,
          list(
            status = fit$output$output$status$code,
            converged = fit$converged,
            time = c(
              fit = time_fit[["elapsed"]],
              wald = time_wald[["elapsed"]],
              mc = time_mc[["elapsed"]]
            )
          )
        )
        next
      }
      old <- golden$results[[name]]
      ref <- reference$results[[name]]
      testthat::test_that(
        paste(text, name),
        {
          if (name %in% not_converged) {
            testthat::expect_false(fit$converged)
            testthat::expect_false(old$converged)
            keys <- "minus2ll"
          } else {
            testthat::expect_true(fit$converged)
            keys <- names(new)
            for (k in c("minus2ll", "coef")) {
              testthat::expect_lte(
                object = MaxDiff(ref[[k]], new[[k]]),
                expected = tol_ref,
                label = paste("1.0.4", k)
              )
            }
          }
          for (k in keys) {
            testthat::expect_lte(
              object = MaxDiff(old[[k]], new[[k]]),
              expected = tol,
              label = k
            )
          }
        }
      )
    }
    if (write) {
      saveRDS(
        object = list(
          version = as.character(utils::packageVersion("metaDyn")),
          size = "small",
          n = golden$n,
          date = Sys.time(),
          r = R.version.string,
          openmx = as.character(utils::packageVersion("OpenMx")),
          results = results
        ),
        file = file.path(
          dirname(.GoldenPath("1.0.4")),
          paste0("golden-metaDyn-", version, "-small.Rds")
        ),
        compress = "xz"
      )
      message("Wrote the ", version, " golden outputs.")
    }
  },
  text = "test-benchmark-metaDyn-golden",
  tol = 1e-6,
  tol_ref = 1e-4,
  version = "1.0.4.9003"
)
