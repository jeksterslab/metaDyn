## ---- test-metaDyn-print
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "print and print.summary output and return values"),
      code = {
        fit <- .TestFit(design = "random")
        output <- utils::capture.output(out <- print(x = fit))
        testthat::expect_identical(object = out, expected = fit)
        testthat::expect_true(
          object = any(grepl(pattern = "^Call:", x = output))
        )
        testthat::expect_true(object = any(grepl(pattern = "Wald", x = output)))
        testthat::expect_false(
          object = any(grepl(pattern = "^Note:", x = output))
        )
        output <- utils::capture.output(
          print(x = fit, ci_type = "mc", nrep = 10L, seed = 1, ncores = 1L)
        )
        testthat::expect_true(
          object = any(grepl(pattern = "Monte Carlo", x = output))
        )
        s <- summary(object = fit, robust = TRUE)
        output <- utils::capture.output(out <- print(x = s))
        testthat::expect_identical(object = out, expected = s)
        testthat::expect_true(
          object = any(grepl(pattern = "Sandwich", x = output))
        )
        testthat::expect_error(object = print(x = fit, ci_type = "boot"))
      }
    )
    testthat::test_that(
      desc = paste(text, "notes for non-convergence and adjusted v"),
      code = {
        fit <- .TestFit(design = "random")
        fit$converged <- FALSE
        fit$v_adjusted[1] <- TRUE
        output <- utils::capture.output(print(x = fit))
        testthat::expect_true(
          object = any(grepl(pattern = "did not converge", x = output))
        )
        testthat::expect_true(
          object = any(grepl(pattern = "1 of 30 sampling", x = output))
        )
      }
    )
  },
  text = "test-metaDyn-print"
)
