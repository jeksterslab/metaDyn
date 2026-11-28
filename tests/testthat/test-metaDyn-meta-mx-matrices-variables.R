## ---- test-metaDyn-meta-mx-matrices-variables
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sim <- .TestSim(n = 5, covariate = TRUE)
    .Build <- function(random, covariate, fixed_x) {
      out <- metaDyn:::.MetaMxMatricesVariables(
        x = sim$x,
        v = sim$v,
        p = 2,
        m = 1,
        n = 5,
        xnames = "x1",
        vnames = c("v11", "v21", "v22"),
        random = random,
        covariate = covariate,
        fixed_x = fixed_x
      )
      vapply(
        X = out,
        FUN = function(x) {
          x@name
        },
        FUN.VALUE = character(length = 1)
      )
    }
    testthat::test_that(
      desc = paste(text, "v always; x for fixed covariates; v_hat if random"),
      code = {
        testthat::expect_setequal(
          object = .Build(FALSE, FALSE, TRUE),
          expected = "v"
        )
        testthat::expect_setequal(
          object = .Build(TRUE, FALSE, TRUE),
          expected = c("v", "v_hat")
        )
        testthat::expect_setequal(
          object = .Build(TRUE, TRUE, TRUE),
          expected = c("v", "v_hat", "x")
        )
        testthat::expect_setequal(
          object = .Build(TRUE, TRUE, FALSE),
          expected = c("v", "v_hat")
        )
      }
    )
  },
  text = "test-metaDyn-meta-mx-matrices-variables"
)
