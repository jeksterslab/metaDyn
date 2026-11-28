## ---- test-metaDyn-meta-i-sqr
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "tau_sqr / (tau_sqr + v_hat), by diagonal element"),
      code = {
        tau_sqr <- matrix(data = c(0.05, 0.01, 0.01, 0.04), nrow = 2)
        v_hat <- matrix(data = c(0.02, 0.03))
        algebras <- metaDyn:::.MetaISqr(p = 2)
        out <- .TestEval(
          algebras = algebras,
          matrices = list(tau_sqr = tau_sqr, v_hat = v_hat),
          name = "i_sqr"
        )
        testthat::expect_equal(
          object = c(out),
          expected = diag(x = tau_sqr) / (diag(x = tau_sqr) + c(v_hat))
        )
        testthat::expect_equal(
          object = dimnames(x = algebras$i_sqr_vec)[[1]],
          expected = c("i_sqr[1,1]", "i_sqr[2,1]")
        )
      }
    )
  },
  text = "test-metaDyn-meta-i-sqr"
)
