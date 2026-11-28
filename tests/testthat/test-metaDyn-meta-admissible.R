## ---- test-metaDyn-meta-admissible
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "finite and non-finite fits"),
      code = {
        for (design in .test_designs) {
          testthat::expect_true(
            object = .TestFit(design = design)$admissible,
            label = design
          )
        }
        fit <- .TestFit(design = "random")
        testthat::expect_true(object = metaDyn:::.MetaAdmissible(fit))
        bad_se <- fit
        bad_se$output@output$vcov[1, 1] <- NaN
        testthat::expect_false(object = metaDyn:::.MetaAdmissible(bad_se))
        bad_fit <- fit
        bad_fit$output <- .TestNormalFit()
        testthat::expect_false(object = metaDyn:::.MetaAdmissible(bad_fit))
        bad_fit$admissible <- FALSE
        testthat::expect_match(
          object = metaDyn:::.MetaNotes(bad_fit),
          regexp = "not admissible",
          all = FALSE
        )
      }
    )
  },
  text = "test-metaDyn-meta-admissible"
)
