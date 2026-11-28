## ---- test-metaDyn-mx-helper-sigma-diag-from-ldl-softplus-algebra
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "diag(softplus(d) + 1e-8), stable for large |d|"),
      code = {
        d <- c(-40, 0, 40)
        alg <- metaDyn:::.MxHelperSigmaDiagFromLDLSoftplusAlgebra(
          column = "d",
          name = "s"
        )
        out <- .TestEval(
          algebras = list(alg),
          matrices = list(d = matrix(data = d)),
          name = "s"
        )
        testthat::expect_equal(
          object = out,
          expected = diag(x = metaDyn:::.MxHelperSoftplus(d) + 1e-8),
          tolerance = 1e-10
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-sigma-diag-from-ldl-softplus-algebra"
)
