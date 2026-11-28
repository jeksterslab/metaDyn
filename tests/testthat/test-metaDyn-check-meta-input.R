## ---- test-metaDyn-check-meta-input
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sim <- .TestSim(n = 5, covariate = TRUE, distal = TRUE)
    y <- sim$y
    v <- sim$v
    testthat::test_that(
      desc = paste(text, "valid input returns p"),
      code = {
        testthat::expect_equal(
          object = metaDyn:::.CheckMetaInput(
            y = y,
            v = v,
            x = sim$x,
            z = sim$z
          ),
          expected = 2
        )
        x_na <- sim$x
        x_na[[2]] <- NA_real_
        testthat::expect_equal(
          object = metaDyn:::.CheckMetaInput(y = y, v = v, x = x_na),
          expected = 2
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "y"),
      code = {
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = list(), v = list()),
          regexp = "non-empty list"
        )
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = c(1, 2), v = v),
          regexp = "non-empty list"
        )
        bad <- y
        bad[[3]] <- c(1, NA)
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = bad, v = v),
          regexp = "element\\(s\\): 3"
        )
        bad <- y
        bad[[4]] <- 1
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = bad, v = v),
          regexp = "same length \\(2\\)"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "v"),
      code = {
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = v[-1]),
          regexp = "same length as `y` \\(5\\)"
        )
        bad <- v
        bad[[2]] <- diag(x = 3)
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = bad),
          regexp = "2 by 2"
        )
        bad <- v
        bad[[2]][1, 2] <- bad[[2]][1, 2] + 0.1
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = bad),
          regexp = "symmetric"
        )
        bad <- v
        bad[[5]][1, 1] <- Inf
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = bad),
          regexp = "element\\(s\\): 5"
        )
        bad <- v
        bad[[1]] <- c(1, 0, 0, 1)
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = bad),
          regexp = "element\\(s\\): 1"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "x and z"),
      code = {
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = v, x = sim$x[-1]),
          regexp = "`x` must be a list with the same length"
        )
        bad <- sim$z
        bad[[2]] <- "a"
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = v, z = bad),
          regexp = "`z` must be a numeric vector"
        )
        bad <- sim$x
        bad[[3]] <- c(1, 2)
        testthat::expect_error(
          object = metaDyn:::.CheckMetaInput(y = y, v = v, x = bad),
          regexp = "All elements of `x`"
        )
      }
    )
  },
  text = "test-metaDyn-check-meta-input"
)
