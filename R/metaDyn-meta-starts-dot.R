.MetaStarts <- function(raw_data,
                        fixed_x,
                        xnames,
                        ynames,
                        znames,
                        alpha_values,
                        mu_x_values,
                        sigma_x_d_values,
                        sigma_x_l_values,
                        gamma_values,
                        kappa_values,
                        phi_values,
                        omega_values,
                        tau_sqr_d_values,
                        tau_sqr_l_values,
                        psi_d_values,
                        psi_l_values) {
  .CovStartValues <- function(sigma,
                              min_diag = 0.001) {
    if (is.null(x = dim(x = sigma))) {
      sigma <- matrix(
        data = sigma,
        nrow = 1,
        ncol = 1
      )
    }
    sigma_diag <- diag(x = sigma)
    sigma_diag <- ifelse(
      test = is.na(x = sigma_diag) | sigma_diag <= min_diag,
      yes = min_diag,
      no = sigma_diag
    )
    diag(x = sigma) <- sigma_diag
    if (ncol(x = sigma) == 1) {
      out <- list(
        d_values = .MxHelperInvSoftplus(c(sigma)),
        l_values = NULL
      )
    } else {
      ldl_sigma <- .MxHelperLDL(
        x = sigma
      )
      out <- list(
        d_values = ldl_sigma$uc_d,
        l_values = ldl_sigma$s_l
      )
    }
    out
  }
  complete <- stats::complete.cases(raw_data)
  if (!any(complete)) {
    message(
      paste(
        "No complete rows.",
        "Ordinary least squares starting values cannot be provided."
      )
    )
  } else {
    raw_data_complete <- as.matrix(
      x = raw_data[
        complete, ,
        drop = FALSE
      ]
    )
    y_obs <- raw_data_complete[
      ,
      ynames,
      drop = FALSE
    ]
    if (!is.null(x = xnames)) {
      x_obs <- raw_data_complete[
        ,
        xnames,
        drop = FALSE
      ]
    } else {
      x_obs <- NULL
    }
    # Stochastic x starts.
    # These are independent of whether alpha/gamma starts were supplied.
    if (!fixed_x && !is.null(x = xnames)) {
      if (is.null(x = mu_x_values)) {
        mu_x_values <- colMeans(
          x = x_obs
        )
      }
      if (is.null(x = sigma_x_d_values) || is.null(x = sigma_x_l_values)) {
        sigma_x <- stats::var(
          x = x_obs
        )
        sigma_x_starts <- .CovStartValues(
          sigma = sigma_x
        )
        if (is.null(x = sigma_x_d_values)) {
          sigma_x_d_values <- sigma_x_starts$d_values
        }
        if (is.null(x = sigma_x_l_values)) {
          sigma_x_l_values <- sigma_x_starts$l_values
        }
      }
    }
    # y on x, or y intercept only when no x is available.
    if (is.null(x = xnames)) {
      if (is.null(x = alpha_values)) {
        alpha_values <- colMeans(
          x = y_obs
        )
      }
      if (is.null(x = tau_sqr_d_values) || is.null(x = tau_sqr_l_values)) {
        tau_sqr <- stats::var(
          x = y_obs
        )
        tau_sqr_starts <- .CovStartValues(
          sigma = tau_sqr
        )
        if (is.null(x = tau_sqr_d_values)) {
          tau_sqr_d_values <- tau_sqr_starts$d_values
        }
        if (is.null(x = tau_sqr_l_values)) {
          tau_sqr_l_values <- tau_sqr_starts$l_values
        }
      }
    } else {
      need_y_ols <- (
        is.null(x = alpha_values) ||
          is.null(x = gamma_values) ||
          is.null(x = tau_sqr_d_values) ||
          is.null(x = tau_sqr_l_values)
      )
      if (need_y_ols) {
        x_mat <- cbind(
          1,
          x_obs
        )
        colnames(x = x_mat) <- c(
          "intercept",
          xnames
        )
        qrx <- qr(
          x = x_mat
        )
        gamma_hat <- t(
          x = qr.coef(
            qr = qrx,
            y = y_obs
          )
        )
        if (is.null(x = alpha_values)) {
          alpha_values <- gamma_hat[
            ,
            "intercept",
            drop = TRUE
          ]
        }
        if (is.null(x = gamma_values)) {
          gamma_values <- gamma_hat[
            ,
            xnames,
            drop = FALSE
          ]
        }
        if (is.null(x = tau_sqr_d_values) || is.null(x = tau_sqr_l_values)) {
          tau_sqr <- (
            crossprod(
              x = y_obs - x_mat %*% t(x = gamma_hat)
            ) / (
              nrow(x = y_obs) - qrx$rank
            )
          )
          tau_sqr_starts <- .CovStartValues(
            sigma = tau_sqr
          )
          if (is.null(x = tau_sqr_d_values)) {
            tau_sqr_d_values <- tau_sqr_starts$d_values
          }
          if (is.null(x = tau_sqr_l_values)) {
            tau_sqr_l_values <- tau_sqr_starts$l_values
          }
        }
      }
    }
    # z on y, or z on x + y.
    # These are pragmatic OLS starts; the fitted model still uses
    # latent effect sizes to predict z.
    if (!is.null(x = znames)) {
      z_obs <- raw_data_complete[
        ,
        znames,
        drop = FALSE
      ]
      if (is.null(x = xnames)) {
        need_z_ols <- (
          is.null(x = kappa_values) ||
            is.null(x = phi_values) ||
            is.null(x = psi_d_values) ||
            is.null(x = psi_l_values)
        )
        if (need_z_ols) {
          y_mat <- cbind(
            1,
            y_obs
          )
          colnames(x = y_mat) <- c(
            "intercept",
            ynames
          )
          qry <- qr(
            x = y_mat
          )
          phi_hat <- t(
            x = qr.coef(
              qr = qry,
              y = z_obs
            )
          )
          if (is.null(x = kappa_values)) {
            kappa_values <- phi_hat[
              ,
              "intercept",
              drop = TRUE
            ]
          }
          if (is.null(x = phi_values)) {
            phi_values <- phi_hat[
              ,
              ynames,
              drop = FALSE
            ]
          }
          if (is.null(x = psi_d_values) || is.null(x = psi_l_values)) {
            psi <- (
              crossprod(
                x = z_obs - y_mat %*% t(x = phi_hat)
              ) / (
                nrow(x = z_obs) - qry$rank
              )
            )
            psi_starts <- .CovStartValues(
              sigma = psi
            )
            if (is.null(x = psi_d_values)) {
              psi_d_values <- psi_starts$d_values
            }
            if (is.null(x = psi_l_values)) {
              psi_l_values <- psi_starts$l_values
            }
          }
        }
      } else {
        need_z_ols <- (
          is.null(x = kappa_values) ||
            is.null(x = omega_values) ||
            is.null(x = phi_values) ||
            is.null(x = psi_d_values) ||
            is.null(x = psi_l_values)
        )
        if (need_z_ols) {
          xy_mat <- cbind(
            1,
            x_obs,
            y_obs
          )
          colnames(x = xy_mat) <- c(
            "intercept",
            xnames,
            ynames
          )
          qrxy <- qr(
            x = xy_mat
          )
          phi_hat <- t(
            x = qr.coef(
              qr = qrxy,
              y = z_obs
            )
          )
          if (is.null(x = kappa_values)) {
            kappa_values <- phi_hat[
              ,
              "intercept",
              drop = TRUE
            ]
          }
          if (is.null(x = omega_values)) {
            omega_values <- phi_hat[
              ,
              xnames,
              drop = FALSE
            ]
          }
          if (is.null(x = phi_values)) {
            phi_values <- phi_hat[
              ,
              ynames,
              drop = FALSE
            ]
          }
          if (is.null(x = psi_d_values) || is.null(x = psi_l_values)) {
            psi <- (
              crossprod(
                x = z_obs - xy_mat %*% t(x = phi_hat)
              ) / (
                nrow(x = z_obs) - qrxy$rank
              )
            )
            psi_starts <- .CovStartValues(
              sigma = psi
            )
            if (is.null(x = psi_d_values)) {
              psi_d_values <- psi_starts$d_values
            }
            if (is.null(x = psi_l_values)) {
              psi_l_values <- psi_starts$l_values
            }
          }
        }
      }
    }
  }
  list(
    alpha_values = alpha_values,
    mu_x_values = mu_x_values,
    sigma_x_d_values = sigma_x_d_values,
    sigma_x_l_values = sigma_x_l_values,
    gamma_values = gamma_values,
    kappa_values = kappa_values,
    phi_values = phi_values,
    omega_values = omega_values,
    tau_sqr_d_values = tau_sqr_d_values,
    tau_sqr_l_values = tau_sqr_l_values,
    psi_d_values = psi_d_values,
    psi_l_values = psi_l_values
  )
}
