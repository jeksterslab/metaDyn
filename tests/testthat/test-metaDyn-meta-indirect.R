## ---- test-metaDyn-meta-indirect
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "direct, indirect, total, and specific effects"),
      code = {
        gamma <- matrix(data = c(0.2, 0.1, -0.1, 0.3), nrow = 2)
        phi <- matrix(data = c(0.4, 0.1, -0.3, 0.2), nrow = 2)
        omega <- matrix(data = c(0.2, 0, 0.1, -0.2), nrow = 2)
        algebras <- metaDyn:::.MetaIndirect(
          ynames = c("y1", "y2"),
          xnames = c("x1", "x2"),
          znames = c("z1", "z2")
        )
        mats <- list(gamma = gamma, phi = phi, omega = omega)
        .Eval <- function(name) {
          .TestEval(algebras = algebras, matrices = mats, name = name)
        }
        testthat::expect_equal(object = .Eval("direct"), expected = omega)
        testthat::expect_equal(
          object = .Eval("indirect"),
          expected = phi %*% gamma
        )
        testthat::expect_equal(
          object = .Eval("total"),
          expected = omega + phi %*% gamma
        )
        testthat::expect_equal(
          object = c(.Eval("indirect_vec")),
          expected = c(phi %*% gamma)
        )
        # specific: x2 -> y1 -> z2 is phi[2, 1] * gamma[1, 2]
        testthat::expect_equal(
          object = c(.Eval("ie_x2_y1_z2")),
          expected = phi[2, 1] * gamma[1, 2]
        )
        names_out <- vapply(
          X = algebras,
          FUN = function(x) {
            x@name
          },
          FUN.VALUE = character(length = 1)
        )
        testthat::expect_equal(
          object = sum(grepl(pattern = "^ie_", x = names_out)),
          expected = 8
        )
        testthat::expect_equal(
          object = dimnames(x = algebras$direct_vec)[[1]],
          expected = c("de[1,1]", "de[2,1]", "de[1,2]", "de[2,2]")
        )
      }
    )
  },
  text = "test-metaDyn-meta-indirect"
)
