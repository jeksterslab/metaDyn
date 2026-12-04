.MetaFit <- function(y,
                     v,
                     x,
                     z,
                     p,
                     m,
                     r,
                     n,
                     random,
                     covariate,
                     distal,
                     fixed_x,
                     alpha_free,
                     alpha_values,
                     alpha_lbound,
                     alpha_ubound,
                     tau_sqr_diag,
                     tau_sqr_d_free,
                     tau_sqr_d_values,
                     tau_sqr_d_lbound,
                     tau_sqr_d_ubound,
                     tau_sqr_l_free,
                     tau_sqr_l_values,
                     tau_sqr_l_lbound,
                     tau_sqr_l_ubound,
                     mu_x_free,
                     mu_x_values,
                     mu_x_lbound,
                     mu_x_ubound,
                     sigma_x_d_free,
                     sigma_x_d_values,
                     sigma_x_d_lbound,
                     sigma_x_d_ubound,
                     sigma_x_l_free,
                     sigma_x_l_values,
                     sigma_x_l_lbound,
                     sigma_x_l_ubound,
                     gamma_free,
                     gamma_values,
                     gamma_lbound,
                     gamma_ubound,
                     kappa_free,
                     kappa_values,
                     kappa_lbound,
                     kappa_ubound,
                     phi_free,
                     phi_values,
                     phi_lbound,
                     phi_ubound,
                     omega_free,
                     omega_values,
                     omega_lbound,
                     omega_ubound,
                     psi_diag,
                     psi_d_free,
                     psi_d_values,
                     psi_d_lbound,
                     psi_d_ubound,
                     psi_l_free,
                     psi_l_values,
                     psi_l_lbound,
                     psi_l_ubound,
                     alpha,
                     seed,
                     tries_explore,
                     tries_local,
                     max_attempts,
                     silent,
                     ncores) {
  grad_tol <- 1e-2
  nd_tol <- 1e-4

  if (!is.null(x = seed)) {
    old_seed <- .SeedSave()
    on.exit(
      expr = .SeedRestore(seed = old_seed),
      add = TRUE
    )
    set.seed(seed = seed)
  }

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

  # nocov start
  if (!is.null(x = ncores)) {
    ncores <- as.integer(x = ncores)

    if (ncores > 1) {
      OpenMx::mxOption(
        key = "Number of Threads",
        value = ncores
      )
    }
  }
  # nocov end

  model <- .MetaModel(
    y = y,
    v = v,
    x = x,
    z = z,
    p = p,
    m = m,
    r = r,
    n = n,
    random = random,
    covariate = covariate,
    distal = distal,
    fixed_x = fixed_x,
    alpha_free = alpha_free,
    alpha_values = alpha_values,
    alpha_lbound = alpha_lbound,
    alpha_ubound = alpha_ubound,
    tau_sqr_diag = tau_sqr_diag,
    tau_sqr_d_free = tau_sqr_d_free,
    tau_sqr_d_values = tau_sqr_d_values,
    tau_sqr_d_lbound = tau_sqr_d_lbound,
    tau_sqr_d_ubound = tau_sqr_d_ubound,
    tau_sqr_l_free = tau_sqr_l_free,
    tau_sqr_l_values = tau_sqr_l_values,
    tau_sqr_l_lbound = tau_sqr_l_lbound,
    tau_sqr_l_ubound = tau_sqr_l_ubound,
    mu_x_free = mu_x_free,
    mu_x_values = mu_x_values,
    mu_x_lbound = mu_x_lbound,
    mu_x_ubound = mu_x_ubound,
    sigma_x_d_free = sigma_x_d_free,
    sigma_x_d_values = sigma_x_d_values,
    sigma_x_d_lbound = sigma_x_d_lbound,
    sigma_x_d_ubound = sigma_x_d_ubound,
    sigma_x_l_free = sigma_x_l_free,
    sigma_x_l_values = sigma_x_l_values,
    sigma_x_l_lbound = sigma_x_l_lbound,
    sigma_x_l_ubound = sigma_x_l_ubound,
    gamma_free = gamma_free,
    gamma_values = gamma_values,
    gamma_lbound = gamma_lbound,
    gamma_ubound = gamma_ubound,
    kappa_free = kappa_free,
    kappa_values = kappa_values,
    kappa_lbound = kappa_lbound,
    kappa_ubound = kappa_ubound,
    phi_free = phi_free,
    phi_values = phi_values,
    phi_lbound = phi_lbound,
    phi_ubound = phi_ubound,
    omega_free = omega_free,
    omega_values = omega_values,
    omega_lbound = omega_lbound,
    omega_ubound = omega_ubound,
    psi_diag = psi_diag,
    psi_d_free = psi_d_free,
    psi_d_values = psi_d_values,
    psi_d_lbound = psi_d_lbound,
    psi_d_ubound = psi_d_ubound,
    psi_l_free = psi_l_free,
    psi_l_values = psi_l_values,
    psi_l_lbound = psi_l_lbound,
    psi_l_ubound = psi_l_ubound,
    alpha = alpha
  )

  # Parameters in tau_sqr_d are the unconstrained
  # softplus parameters underlying the diagonal of T^2.
  #
  # Their lower bound is an admissible boundary:
  # reaching it corresponds to effectively zero
  # between-unit heterogeneity.
  free_parameters <- OpenMx::omxGetParameters(
    model = model
  )

  estimable <- .MetaCheckEstimable(
    k = length(x = free_parameters),
    n = n,
    p = p,
    m = m,
    r = r,
    random = random,
    fixed_x = fixed_x
  )

  tau_sqr_d_labels <- grep(
    pattern = "^tau_sqr_d(_|$)",
    x = names(x = free_parameters),
    value = TRUE
  )

  allowed_bounds <- list(
    lower = tau_sqr_d_labels,
    upper = character(length = 0)
  )

  model <- .MxHelperRun(
    model = model,
    grad_tol = grad_tol,
    nd_tol = nd_tol,
    ok_codes = 0L,
    require_finite_fit = TRUE,
    hess_tol_abs = 1e-8,
    hess_tol_rel = 1e-10,
    check_condition = FALSE,
    cond_max = 1e12,
    silent = silent
  )

  if (
    .MxHelperNeedsRescue(
      model = model,
      grad_tol = grad_tol,
      nd_tol = nd_tol,
      ok_codes = 0L,
      require_finite_fit = TRUE,
      hess_tol_abs = 1e-8,
      hess_tol_rel = 1e-10,
      check_condition = FALSE,
      cond_max = 1e12,
      abs_bnd_tol = 1e-6,
      rel_bnd_tol = 1e-4,
      allowed_bounds = allowed_bounds
    )
  ) {
    model <- .MxHelperEnsureGoodHessian(
      model = model,
      tries_explore = tries_explore,
      tries_local = tries_local,
      max_attempts = max_attempts,
      grad_tol = grad_tol,
      nd_tol = nd_tol,
      hess_tol_abs = 1e-8,
      hess_tol_rel = 1e-10,
      check_condition = FALSE,
      cond_max = 1e12,
      abs_bnd_tol = 1e-6,
      rel_bnd_tol = 1e-4,
      factor = 10,
      relax_on_last = TRUE,
      relax_exclude = NULL,
      protect_lb_zero = TRUE,
      ok_codes = 0L,
      require_finite_fit = TRUE,
      rerun_code6 = TRUE,
      relax_streak = 3,
      relax_min_attempt = 3,
      silent = silent,
      allowed_bounds = allowed_bounds
    )
  }

  converged <- !.MxHelperNeedsRescue(
    model = model,
    grad_tol = grad_tol,
    nd_tol = nd_tol,
    ok_codes = 0L,
    require_finite_fit = TRUE,
    hess_tol_abs = 1e-8,
    hess_tol_rel = 1e-10,
    check_condition = FALSE,
    cond_max = 1e12,
    abs_bnd_tol = 1e-6,
    rel_bnd_tol = 1e-4,
    allowed_bounds = allowed_bounds
  )

  list(
    model = model,
    converged = converged,
    criterion = .MetaCriterion(
      model = model,
      converged = converged,
      grad_tol = grad_tol,
      nd_tol = nd_tol
    ),
    estimable = estimable
  )
}
