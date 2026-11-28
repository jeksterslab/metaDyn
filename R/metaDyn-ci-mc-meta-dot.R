.CIMCMeta <- function(object,
                      alpha,
                      nrep,
                      seed,
                      ncores) {
  if (!is.null(x = seed)) {
    old_seed <- .SeedSave()
    on.exit(
      expr = .SeedRestore(seed = old_seed),
      add = TRUE
    )
    set.seed(seed = seed)
  }
  model <- object$output
  mat_names <- c(
    names(x = model$algebras),
    names(x = model$matrices)
  )
  .EvalByNameVec <- function(name,
                             model) {
    out <- OpenMx::mxEvalByName(
      name = name,
      model = model,
      compute = TRUE
    )
    out_vec <- c(out)
    if (grepl(pattern = "^ie_", x = name) && length(x = out_vec) == 1L) {
      out_names <- name
    } else {
      out_names <- rownames(x = out)
      if (is.null(
        x = out_names
      ) || length(x = out_names) != length(x = out_vec)) {
        out_names <- names(x = out_vec)
      }
      if (is.null(
        x = out_names
      ) || anyNA(x = out_names) || any(!nzchar(x = out_names))) {
        out_names <- paste0(
          name,
          "[",
          seq_along(along.with = out_vec),
          "]"
        )
      }
    }
    names(x = out_vec) <- out_names
    out_vec
  }
  .Rmvn <- function(n,
                    mu,
                    sigma) {
    sigma <- 0.5 * (
      sigma + t(x = sigma)
    )
    eig <- eigen(
      x = sigma,
      symmetric = TRUE
    )
    eig$values <- ifelse(
      test = eig$values < 0,
      yes = 0,
      no = eig$values
    )
    root <- eig$vectors %*% diag(
      x = sqrt(x = eig$values),
      nrow = length(x = eig$values),
      ncol = length(x = eig$values)
    )
    z <- matrix(
      data = stats::rnorm(
        n = n * length(x = mu)
      ),
      nrow = n,
      ncol = length(x = mu)
    )
    out <- sweep(
      x = z %*% t(x = root),
      MARGIN = 2,
      STATS = mu,
      FUN = "+"
    )
    colnames(x = out) <- names(x = mu)
    out
  }
  .CIMC <- function(est,
                    draws,
                    alpha,
                    theta = 0) {
    probs <- .ProbsofAlpha(
      alpha = alpha
    )
    r <- colSums(
      x = !is.na(x = draws)
    )
    se <- apply(
      X = draws,
      MARGIN = 2,
      FUN = function(x) {
        stats::sd(
          x = x,
          na.rm = TRUE
        )
      }
    )
    ci <- apply(
      X = draws,
      MARGIN = 2,
      FUN = function(x) {
        if (all(is.na(x = x))) {
          rep(
            x = NA_real_,
            times = length(x = probs)
          )
        } else {
          stats::quantile(
            x = x,
            probs = probs,
            na.rm = TRUE,
            names = FALSE
          )
        }
      }
    )
    ci <- t(x = ci)
    out <- cbind(
      est = est,
      se = se,
      R = r,
      ci
    )
    colnames(x = out) <- c(
      "est",
      "se",
      "R",
      paste0(
        probs * 100,
        "%"
      )
    )
    rownames(x = out) <- names(x = est)
    out
  }

  target_names <- c(
    "alpha_vec",
    "gamma_vec",
    "beta_vec",
    "kappa_vec",
    "phi_vec",
    "omega_vec",
    "psi_vec",
    "mu_x_vec",
    "sigma_x_vec",
    "tau_sqr_vec",
    "i_sqr_vec",
    "direct_vec",
    "indirect_vec",
    "total_vec"
  )
  ie_xyz <- grep(
    pattern = "^ie_x\\d+_y\\d+_z\\d+$",
    x = mat_names,
    value = TRUE
  )
  target_names <- c(
    target_names,
    ie_xyz
  )
  target_names <- target_names[
    target_names %in% mat_names
  ]
  if (length(x = target_names) == 0L) {
    stop(
      paste(
        "No Monte Carlo confidence interval targets were found.",
        "Check that the fitted OpenMx model contains the expected",
        "matrices or algebras."
      ),
      call. = FALSE
    )
  }
  est_list <- lapply(
    X = target_names,
    FUN = .EvalByNameVec,
    model = model
  )
  names(x = est_list) <- target_names
  pars <- stats::coef(
    object = model
  )
  vcov_pars <- stats::vcov(
    object = model
  )
  if (is.null(x = names(x = pars)) || any(!nzchar(x = names(x = pars)))) {
    stop(
      "Free parameters must have names for Monte Carlo confidence intervals.",
      call. = FALSE
    )
  }
  if (is.null(
    x = rownames(x = vcov_pars)
  ) || is.null(x = colnames(x = vcov_pars))) {
    rownames(x = vcov_pars) <- colnames(x = vcov_pars) <- names(x = pars)
  }
  missing_pars <- setdiff(
    x = names(x = pars),
    y = rownames(x = vcov_pars)
  )
  if (length(x = missing_pars) > 0L) {
    stop(
      paste(
        "The parameter covariance matrix is missing the following parameters:",
        paste(
          missing_pars,
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  vcov_pars <- vcov_pars[
    names(x = pars),
    names(x = pars),
    drop = FALSE
  ]
  if (any(!is.finite(x = vcov_pars))) {
    stop(
      "The parameter covariance matrix contains non-finite values.",
      call. = FALSE
    )
  }
  vcov_pars <- 0.5 * (
    vcov_pars + t(x = vcov_pars)
  )
  eigen_values <- eigen(
    x = vcov_pars,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  if (min(eigen_values) < -1e-8 * max(abs(x = eigen_values))) {
    warning(
      paste0(
        "The parameter covariance matrix is not positive semidefinite ",
        "(smallest eigenvalue ",
        format(x = min(eigen_values), digits = 3),
        "); its negative eigenvalues are set to zero ",
        "for the Monte Carlo draws."
      ),
      call. = FALSE
    )
  }
  par_draws <- .Rmvn(
    n = nrep,
    mu = pars,
    sigma = vcov_pars
  )
  draws_list <- lapply(
    X = est_list,
    FUN = function(x) {
      out <- matrix(
        data = NA_real_,
        nrow = nrep,
        ncol = length(x = x)
      )
      colnames(x = out) <- names(x = x)
      out
    }
  )
  names(x = draws_list) <- target_names
  if (is.null(x = ncores)) {
    ncores <- 1L
  } else {
    ncores <- as.integer(x = ncores)
    if (is.na(x = ncores) || ncores < 1L) {
      ncores <- 1L
    }
    ncores <- min(
      ncores,
      parallel::detectCores(),
      nrep
    )
  }
  if (ncores > 1L) {
    # nocov start
    threads <- OpenMx::mxOption(
      key = "Number of Threads"
    )
    on.exit(
      expr = OpenMx::mxOption(
        key = "Number of Threads",
        value = threads
      ),
      add = TRUE
    )
    OpenMx::mxOption(
      key = "Number of Threads",
      value = 1L
    )
    os_type <- Sys.info()["sysname"]
    if (os_type == "Darwin") {
      fork <- TRUE
    } else if (os_type == "Linux") {
      fork <- TRUE
    } else {
      fork <- FALSE
    }
    # nocov end
  } else {
    fork <- FALSE
  }
  # targets compiled once and evaluated in R;
  # kept only if they reproduce mxEvalByName() at the estimates
  target_fun <- .MCTargetFunction(
    model = model,
    targets = target_names,
    pars = names(x = pars)
  )
  mc_reason <- attr(x = target_fun, which = "reason")
  if (!is.function(x = target_fun)) {
    target_fun <- NULL
  } else {
    at_est <- tryCatch(
      expr = target_fun(as.numeric(x = pars)),
      error = function(e) {
        NULL
      }
    )
    same <- !is.null(x = at_est) && all(
      vapply(
        X = target_names,
        FUN = function(name) {
          identical(
            x = unname(obj = at_est[[name]]),
            y = unname(obj = est_list[[name]])
          )
        },
        FUN.VALUE = logical(length = 1)
      )
    )
    if (!same) {
      target_fun <- NULL
      mc_reason <- "the compiled targets differ from mxEvalByName()"
    }
  }
  if (is.null(x = target_fun)) {
    message(
      paste0(
        "Monte Carlo targets are evaluated with mxEvalByName() ",
        "(slower): ",
        mc_reason,
        "."
      )
    )
  }
  .OneDraw <- function(i) {
    values_i <- as.numeric(
      x = par_draws[i, ]
    )
    names(x = values_i) <- names(x = pars)
    fast <- NULL
    if (!is.null(x = target_fun)) {
      fast <- tryCatch(
        expr = target_fun(values_i),
        error = function(e) {
          NULL
        }
      )
      # a failed draw falls back to mxEvalByName(), target by target
    }
    if (!is.null(x = fast)) {
      for (name in target_names) {
        names(x = fast[[name]]) <- names(x = est_list[[name]])
      }
      out <- list(
        ok = TRUE,
        values = fast,
        errors = NULL
      )
    } else {
      model_i <- tryCatch(
        expr = OpenMx::omxSetParameters(
          model = model,
          labels = names(x = values_i),
          values = values_i
        ),
        error = function(e) {
          NULL
        }
      )
      if (is.null(x = model_i)) {
        out <- list(
          ok = FALSE,
          values = NULL,
          errors = NULL
        )
      } else {
        errors <- list()
        values <- lapply(
          X = target_names,
          FUN = function(name) {
            tryCatch(
              expr = .EvalByNameVec(
                name = name,
                model = model_i
              ),
              error = function(e) {
                errors[[name]] <<- conditionMessage(c = e)
                rep(
                  x = NA_real_,
                  times = length(x = est_list[[name]])
                )
              }
            )
          }
        )
        names(x = values) <- target_names
        out <- list(
          ok = TRUE,
          values = values,
          errors = errors
        )
      }
    }
    out
  }
  if (ncores > 1L) {
    # nocov start
    if (fork) {
      draw_results <- parallel::mclapply(
        X = seq_len(length.out = nrep),
        FUN = .OneDraw,
        mc.cores = ncores
      )
    } else {
      cl <- parallel::makeCluster(spec = ncores)
      on.exit(
        expr = parallel::stopCluster(cl = cl),
        add = TRUE
      )
      draw_results <- parallel::parLapply(
        cl = cl,
        X = seq_len(length.out = nrep),
        fun = .OneDraw
      )
    }
    # nocov end
  } else {
    draw_results <- lapply(
      X = seq_len(length.out = nrep),
      FUN = .OneDraw
    )
  }
  ok <- vapply(
    X = draw_results,
    FUN = function(x) {
      isTRUE(x = x$ok)
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!any(ok)) {
    stop(
      "No valid Monte Carlo draws were generated.",
      call. = FALSE
    )
  }
  for (j in seq_along(along.with = target_names)) {
    target_name <- target_names[j]

    for (i in seq_len(length.out = nrep)) {
      if (ok[i]) {
        draws_list[[j]][i, ] <- draw_results[[i]]$values[[target_name]]
      }
    }
  }
  draws_list <- lapply(
    X = draws_list,
    FUN = function(x) {
      x[
        ok, ,
        drop = FALSE
      ]
    }
  )
  out <- list()
  if ("alpha_vec" %in% target_names) {
    out$y0 <- .CIMC(
      est = est_list$alpha_vec,
      draws = draws_list$alpha_vec,
      alpha = alpha
    )
  }
  if ("gamma_vec" %in% target_names) {
    out$y1 <- .CIMC(
      est = est_list$gamma_vec,
      draws = draws_list$gamma_vec,
      alpha = alpha
    )
  }
  if ("beta_vec" %in% target_names) {
    out$yy <- .CIMC(
      est = est_list$beta_vec,
      draws = draws_list$beta_vec,
      alpha = alpha
    )
  }
  if ("kappa_vec" %in% target_names) {
    out$z0 <- .CIMC(
      est = est_list$kappa_vec,
      draws = draws_list$kappa_vec,
      alpha = alpha
    )
  }
  if ("phi_vec" %in% target_names) {
    out$z1 <- .CIMC(
      est = est_list$phi_vec,
      draws = draws_list$phi_vec,
      alpha = alpha
    )
  }
  if ("omega_vec" %in% target_names) {
    out$zx <- .CIMC(
      est = est_list$omega_vec,
      draws = draws_list$omega_vec,
      alpha = alpha
    )
  }
  if ("psi_vec" %in% target_names) {
    out$psi <- .CIMC(
      est = est_list$psi_vec,
      draws = draws_list$psi_vec,
      alpha = alpha
    )
  }
  if ("mu_x_vec" %in% target_names) {
    out$x0 <- .CIMC(
      est = est_list$mu_x_vec,
      draws = draws_list$mu_x_vec,
      alpha = alpha
    )
  }
  if ("sigma_x_vec" %in% target_names) {
    out$sx <- .CIMC(
      est = est_list$sigma_x_vec,
      draws = draws_list$sigma_x_vec,
      alpha = alpha
    )
  }
  if ("tau_sqr_vec" %in% target_names) {
    out$t2 <- .CIMC(
      est = est_list$tau_sqr_vec,
      draws = draws_list$tau_sqr_vec,
      alpha = alpha
    )
  }
  if ("i_sqr_vec" %in% target_names) {
    out$i2 <- .CIMC(
      est = est_list$i_sqr_vec,
      draws = draws_list$i_sqr_vec,
      alpha = alpha
    )
  }
  if ("direct_vec" %in% target_names) {
    out$direct_vec <- .CIMC(
      est = est_list$direct_vec,
      draws = draws_list$direct_vec,
      alpha = alpha
    )
  }
  if ("indirect_vec" %in% target_names) {
    out$indirect_vec <- .CIMC(
      est = est_list$indirect_vec,
      draws = draws_list$indirect_vec,
      alpha = alpha
    )
  }
  if ("total_vec" %in% target_names) {
    out$total_vec <- .CIMC(
      est = est_list$total_vec,
      draws = draws_list$total_vec,
      alpha = alpha
    )
  }
  if (length(x = ie_xyz) > 0L) {
    out$ie_xyz <- do.call(
      what = "rbind",
      args = lapply(
        X = ie_xyz,
        FUN = function(name) {
          .CIMC(
            est = est_list[[name]],
            draws = draws_list[[name]],
            alpha = alpha
          )
        }
      )
    )
  }
  out <- out[
    !sapply(
      X = out,
      FUN = is.null
    )
  ]
  if (length(x = out) == 0L) {
    stop(
      "No Monte Carlo confidence interval results were generated.",
      call. = FALSE
    )
  }
  out <- do.call(
    what = "rbind",
    args = out
  )
  storage.mode(x = out) <- "numeric"
  # diagnostics: the numbers above do not depend on them
  failed <- vapply(
    X = draws_list,
    FUN = function(x) {
      sum(apply(X = is.na(x = x), MARGIN = 1, FUN = any))
    },
    FUN.VALUE = integer(length = 1)
  )
  first_error <- vapply(
    X = target_names,
    FUN = function(name) {
      msgs <- unlist(
        x = lapply(
          X = which(x = ok),
          FUN = function(i) {
            draw_results[[i]]$errors[[name]]
          }
        )
      )
      if (length(x = msgs) > 0L) {
        msgs[1]
      } else {
        NA_character_
      }
    },
    FUN.VALUE = character(length = 1)
  )
  attr(x = out, which = "mc") <- list(
    method = if (is.null(x = target_fun)) {
      "mxEvalByName"
    } else {
      "compiled"
    },
    reason = if (is.null(x = target_fun)) {
      mc_reason
    } else {
      NA_character_
    },
    draws = nrep,
    failed_draws = sum(!ok),
    eigen_negative = sum(eigen_values < 0),
    eigen_min = min(eigen_values),
    failed = failed,
    first_error = first_error
  )
  out
}
