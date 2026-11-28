.MetaExtract <- function(object) {
  mat_names <- c(
    names(x = object$output$algebras),
    names(x = object$output$matrices)
  )
  if ("alpha" %in% mat_names) {
    alpha <- OpenMx::mxEvalByName(
      name = "alpha",
      model = object$output,
      compute = TRUE
    )
  } else {
    alpha <- NULL
  }
  if ("beta" %in% mat_names) {
    beta <- OpenMx::mxEvalByName(
      name = "beta",
      model = object$output,
      compute = TRUE
    )
  } else {
    beta <- NULL
  }
  if ("gamma" %in% mat_names) {
    gamma <- OpenMx::mxEvalByName(
      name = "gamma",
      model = object$output,
      compute = TRUE
    )
  } else {
    gamma <- NULL
  }
  if ("mu_x" %in% mat_names) {
    mu_x <- OpenMx::mxEvalByName(
      name = "mu_x",
      model = object$output,
      compute = TRUE
    )
  } else {
    mu_x <- NULL
  }
  if ("sigma_x" %in% mat_names) {
    sigma_x <- OpenMx::mxEvalByName(
      name = "sigma_x",
      model = object$output,
      compute = TRUE
    )
    if (!is.null(x = mu_x)) {
      colnames(x = sigma_x) <- rownames(x = sigma_x) <- rownames(x = mu_x)
    }
  } else {
    sigma_x <- NULL
  }
  if ("kappa" %in% mat_names) {
    kappa <- OpenMx::mxEvalByName(
      name = "kappa",
      model = object$output,
      compute = TRUE
    )
  } else {
    kappa <- NULL
  }
  if ("phi" %in% mat_names) {
    phi <- OpenMx::mxEvalByName(
      name = "phi",
      model = object$output,
      compute = TRUE
    )
  } else {
    phi <- NULL
  }
  if ("omega" %in% mat_names) {
    omega <- OpenMx::mxEvalByName(
      name = "omega",
      model = object$output,
      compute = TRUE
    )
  } else {
    omega <- NULL
  }
  if ("psi" %in% mat_names) {
    psi <- OpenMx::mxEvalByName(
      name = "psi",
      model = object$output,
      compute = TRUE
    )
    colnames(x = psi) <- rownames(x = psi) <- rownames(x = phi)
  } else {
    psi <- NULL
  }
  if ("tau_sqr" %in% mat_names) {
    tau_sqr <- OpenMx::mxEvalByName(
      name = "tau_sqr",
      model = object$output,
      compute = TRUE
    )
    colnames(x = tau_sqr) <- rownames(x = tau_sqr) <- rownames(x = alpha)
  } else {
    tau_sqr <- NULL
  }
  if ("i_sqr" %in% mat_names) {
    i_sqr <- OpenMx::mxEvalByName(
      name = "i_sqr",
      model = object$output,
      compute = TRUE
    )
    rownames(x = i_sqr) <- rownames(x = alpha)
  } else {
    i_sqr <- NULL
  }
  list(
    alpha = alpha,
    beta = beta,
    gamma = gamma,
    mu_x = mu_x,
    sigma_x = sigma_x,
    kappa = kappa,
    phi = phi,
    omega = omega,
    psi = psi,
    tau_sqr = tau_sqr,
    i_sqr = i_sqr
  )
}
