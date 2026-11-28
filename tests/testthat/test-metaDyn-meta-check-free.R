## ---- test-metaDyn-meta-check-free
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    blocks <- c(
      "alpha", "mu_x", "gamma", "kappa", "phi", "omega",
      "tau_sqr_d", "tau_sqr_l", "sigma_x_d", "sigma_x_l", "psi_d", "psi_l"
    )
    null_args <- stats::setNames(
      object = vector(mode = "list", length = 2 * length(x = blocks)),
      nm = c(paste0(blocks, "_free"), paste0(blocks, "_values"))
    )
    .Check <- function(...) {
      args <- utils::modifyList(
        x = c(null_args, list(tau_sqr_diag = FALSE, psi_diag = FALSE)),
        val = list(...)
      )
      do.call(what = metaDyn:::.MetaCheckFree, args = args)
    }
    testthat::test_that(
      desc = paste(text, "fixed elements need values, for every block"),
      code = {
        testthat::expect_null(object = .Check())
        for (block in blocks) {
          args <- stats::setNames(
            object = list(c(TRUE, FALSE)),
            nm = paste0(block, "_free")
          )
          testthat::expect_error(
            object = do.call(what = .Check, args = args),
            regexp = paste0("`", block, "_values`")
          )
          args[[paste0(block, "_values")]] <- c(0, 0)
          testthat::expect_null(object = do.call(what = .Check, args = args))
          args <- stats::setNames(
            object = list(TRUE),
            nm = paste0(block, "_free")
          )
          testthat::expect_null(object = do.call(what = .Check, args = args))
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "lower-triangular blocks are ignored when diagonal"),
      code = {
        testthat::expect_null(
          object = .Check(tau_sqr_diag = TRUE, tau_sqr_l_free = FALSE)
        )
        testthat::expect_null(
          object = .Check(psi_diag = TRUE, psi_l_free = FALSE)
        )
      }
    )
  },
  text = "test-metaDyn-meta-check-free"
)
