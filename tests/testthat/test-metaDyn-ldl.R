## ---- test-metaDyn-ldl
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::skip_on_cran()
    set.seed(seed = 42)
    testthat::test_that(
      desc = paste(text, "LDL reconstructs the input matrix"),
      code = {
        testthat::skip_on_cran()
        a <- matrix(
          data = stats::rnorm(n = 16),
          nrow = 4,
          ncol = 4
        )
        x <- crossprod(x = a) + diag(x = 1e-6, nrow = 4)
        ldl <- metaDyn:::.MxHelperLDL(x)
        inv_ldl <- metaDyn:::.MxHelperInvLDL(s_l = ldl$s_l, uc_d = ldl$uc_d)
        testthat::expect_true(
          object = max(abs(x = x - inv_ldl)) < 1e-8
        )
        testthat::expect_true(
          object = all(
            .SymofVech(.Vech(x), k = 4) == x
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "LDL diagonal entries are positive"),
      code = {
        testthat::skip_on_cran()
        a <- matrix(data = stats::rnorm(n = 25), nrow = 5, ncol = 5)
        x <- crossprod(x = a) + diag(x = 1e-6, nrow = 5)
        out <- metaDyn:::.MxHelperLDL(x)
        testthat::expect_true(
          object = all(out$d > 0)
        )
      }
    )
  },
  text = "test-metaDyn-ldl"
)
