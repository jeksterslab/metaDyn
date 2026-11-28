## ---- test-metaDyn-prep-data
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sim <- .TestSim(n = 3, covariate = TRUE, distal = TRUE)
    args <- list(
      y = sim$y,
      v = sim$v,
      x = sim$x,
      z = sim$z,
      ynames = c("y1", "y2"),
      vnames = c("v11", "v21", "v22"),
      xnames = "x1",
      znames = "z1"
    )
    testthat::test_that(
      desc = paste(text, "columns z, y, v, x in order"),
      code = {
        out <- do.call(
          what = metaDyn:::.PrepData,
          args = c(args, covariate = TRUE, distal = TRUE)
        )
        testthat::expect_s3_class(object = out, class = "data.frame")
        testthat::expect_equal(
          object = names(x = out),
          expected = c("z1", "y1", "y2", "v11", "v21", "v22", "x1")
        )
        testthat::expect_equal(object = out$y2[2], expected = sim$y[[2]][2])
        testthat::expect_equal(object = out$v21[3], expected = sim$v[[3]][2, 1])
        testthat::expect_equal(object = out$x1, expected = unlist(x = sim$x))
        testthat::expect_equal(object = out$z1, expected = unlist(x = sim$z))
      }
    )
    testthat::test_that(
      desc = paste(text, "without covariates and outcomes"),
      code = {
        out <- do.call(
          what = metaDyn:::.PrepData,
          args = c(args, covariate = FALSE, distal = FALSE)
        )
        testthat::expect_equal(
          object = names(x = out),
          expected = c("y1", "y2", "v11", "v21", "v22")
        )
      }
    )
  },
  text = "test-metaDyn-prep-data"
)
