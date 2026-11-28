## ---- test-metaDyn-mx-helper-inv-ldl
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "rebuilds sigma; ignores the upper triangle of s_l"),
      code = {
        sigma <- matrix(
          data = c(2, 0.5, 0.3, 0.5, 1, 0.2, 0.3, 0.2, 1.5),
          nrow = 3
        )
        ldl <- metaDyn:::.MxHelperLDL(sigma)
        s_l <- ldl$s_l
        s_l[upper.tri(x = s_l)] <- 99
        out <- metaDyn:::.MxHelperInvLDL(
          s_l = s_l,
          uc_d = ldl$uc_d
        )
        testthat::expect_equal(
          object = out,
          expected = sigma,
          tolerance = 1e-10
        )
        testthat::expect_true(object = isSymmetric(object = out))
      }
    )
    testthat::test_that(
      desc = paste(text, ".MxHelperLDL replaces a zero diagonal with epsilon"),
      code = {
        out <- metaDyn:::.MxHelperLDL(
          x = diag(x = c(0, 1)),
          epsilon = 1e-4
        )
        testthat::expect_equal(object = out$d, expected = c(1e-4, 1))
        testthat::expect_equal(
          object = out$s_l,
          expected = matrix(data = 0, nrow = 2, ncol = 2)
        )
      }
    )
  },
  text = "test-metaDyn-mx-helper-inv-ldl"
)
