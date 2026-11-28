## ---- test-metaDyn-mx-helper-sigma-from-ldl-softplus-algebra
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "(L + I) diag(softplus(d) + 1e-8) (L + I)'"),
      code = {
        l <- matrix(data = c(0, 0.4, 0, 0), nrow = 2)
        d <- c(-2, 1)
        alg <- metaDyn:::.MxHelperSigmaFromLDLSoftplusAlgebra(
          sdiag = "l",
          column = "d",
          iden = "iden",
          name = "s"
        )
        out <- .TestEval(
          algebras = list(alg),
          matrices = list(l = l, d = matrix(data = d), iden = diag(x = 2)),
          name = "s"
        )
        li <- l + diag(x = 2)
        testthat::expect_equal(
          object = out,
          expected = li %*% diag(
            x = metaDyn:::.MxHelperSoftplus(d) + 1e-8
          ) %*% t(x = li),
          tolerance = 1e-10
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sigma-from-ldl-softplus-algebra"
)
