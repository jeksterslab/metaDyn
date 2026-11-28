.MetaIndirect <- function(ynames,
                          xnames,
                          znames) {
  p <- length(x = ynames)
  m <- length(x = xnames)
  r <- length(x = znames)
  # Direct effect: x to z
  direct <- OpenMx::mxAlgebraFromString(
    algString = "omega",
    name = "direct",
    dimnames = list(
      znames,
      xnames
    )
  )
  direct_idx <- matrix(
    data = NA,
    nrow = r,
    ncol = m
  )
  for (j in seq_len(length.out = m)) {
    for (i in seq_len(length.out = r)) {
      direct_idx[i, j] <- paste0(
        "de[",
        i,
        ",",
        j,
        "]"
      )
    }
  }
  direct_idx <- c(direct_idx)
  direct_vec <- OpenMx::mxAlgebraFromString(
    algString = "cvectorize(direct)",
    name = "direct_vec",
    dimnames = list(
      direct_idx,
      "direct_vec"
    )
  )
  directs <- list(
    direct = direct,
    direct_vec = direct_vec
  )
  # Total indirect effect through all latent effect-size mediators:
  # x_j to eta_1, ..., eta_p to z_i
  # Element (i, j) is sum_k phi[i, k] * gamma[k, j].
  # Assumes beta = 0, so indirect = phi %*% gamma.
  indirect <- OpenMx::mxAlgebraFromString(
    algString = "phi %*% gamma",
    name = "indirect",
    dimnames = list(
      znames,
      xnames
    )
  )
  indirect_idx <- matrix(
    data = NA,
    nrow = r,
    ncol = m
  )
  for (j in seq_len(length.out = m)) {
    for (i in seq_len(length.out = r)) {
      indirect_idx[i, j] <- paste0(
        "ie[",
        i,
        ",",
        j,
        "]"
      )
    }
  }
  indirect_idx <- c(indirect_idx)
  indirect_vec <- OpenMx::mxAlgebraFromString(
    algString = "cvectorize(indirect)",
    name = "indirect_vec",
    dimnames = list(
      indirect_idx,
      "indirect_vec"
    )
  )
  indirects <- list(
    indirect = indirect,
    indirect_vec = indirect_vec
  )
  # Total effect: direct + total indirect through all latent effect sizes.
  total <- OpenMx::mxAlgebraFromString(
    algString = "omega + indirect",
    name = "total",
    dimnames = list(
      znames,
      xnames
    )
  )
  total_idx <- matrix(
    data = NA,
    nrow = r,
    ncol = m
  )
  for (j in seq_len(length.out = m)) {
    for (i in seq_len(length.out = r)) {
      total_idx[i, j] <- paste0(
        "te[",
        i,
        ",",
        j,
        "]"
      )
    }
  }
  total_idx <- c(total_idx)
  total_vec <- OpenMx::mxAlgebraFromString(
    algString = "cvectorize(total)",
    name = "total_vec",
    dimnames = list(
      total_idx,
      "total_vec"
    )
  )
  totals <- list(
    total = total,
    total_vec = total_vec
  )
  # Specific indirect effects:
  # x_j to eta_k to z_i
  # Element is phi[i, k] * gamma[k, j].
  grid_xyz <- expand.grid(
    z = seq_len(length.out = r),
    y = seq_len(length.out = p),
    x = seq_len(length.out = m),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  indirect_xyz <- lapply(
    X = seq_len(length.out = nrow(x = grid_xyz)),
    FUN = function(idx) {
      zi <- grid_xyz$z[idx]
      yi <- grid_xyz$y[idx]
      xi <- grid_xyz$x[idx]
      OpenMx::mxAlgebraFromString(
        algString = paste0(
          "phi[",
          zi,
          ",",
          yi,
          "] * gamma[",
          yi,
          ",",
          xi,
          "]"
        ),
        name = paste0(
          "ie_",
          xnames[xi],
          "_",
          ynames[yi],
          "_",
          znames[zi]
        ),
        dimnames = list(
          znames[zi],
          xnames[xi]
        )
      )
    }
  )
  c(
    directs,
    indirects,
    totals,
    indirect_xyz
  )
}
