## ---- test-metaDyn-align-id
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    object <- list(
      converged = c("1" = TRUE, "2" = FALSE, "3" = TRUE)
    )
    testthat::test_that(
      desc = paste(text, "NULL, named, and unnamed input"),
      code = {
        testthat::expect_null(
          object = metaDyn:::.AlignID(w = NULL, object = object, arg = "x")
        )
        w <- list("3" = 30, "1" = 10, "2" = 20, "9" = 90)
        testthat::expect_equal(
          object = metaDyn:::.AlignID(w = w, object = object, arg = "x"),
          expected = list("1" = 10, "3" = 30)
        )
        testthat::expect_equal(
          object = metaDyn:::.AlignID(
            w = list(10, 20, 30),
            object = object,
            arg = "x"
          ),
          expected = list(10, 30)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "ID prefixes are ignored"),
      code = {
        prefixed <- list(
          converged = c("DTVAR_ID1" = TRUE, "DTVAR_ID2" = TRUE)
        )
        testthat::expect_equal(
          object = metaDyn:::.AlignID(
            w = list("2" = 2, "1" = 1),
            object = prefixed,
            arg = "x"
          ),
          expected = list("1" = 1, "2" = 2)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = metaDyn:::.AlignID(w = 1:3, object = object, arg = "x"),
          regexp = "`x` must be a list"
        )
        testthat::expect_error(
          object = metaDyn:::.AlignID(
            w = list(1, 3),
            object = object,
            arg = "z"
          ),
          regexp = "`z` has 2 element\\(s\\), but the fitted object has 3"
        )
        testthat::expect_error(
          object = metaDyn:::.AlignID(
            w = list("1" = 1, "2" = 2),
            object = object,
            arg = "x"
          ),
          regexp = "do not include the ID\\(s\\): 3"
        )
        testthat::expect_error(
          object = metaDyn:::.AlignID(
            w = list("1" = 1, "1" = 2, "3" = 3),
            object = object,
            arg = "x"
          ),
          regexp = "must be unique"
        )
      }
    )
  },
  text = "test-metaDyn-align-id"
)
