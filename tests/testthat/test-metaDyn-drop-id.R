## ---- test-metaDyn-drop-id
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    object <- list(
      converged = c("1" = TRUE, "2" = TRUE, "DTVAR_ID3" = TRUE)
    )
    testthat::test_that(
      desc = paste(text, "drops by ID, with or without prefix"),
      code = {
        testthat::expect_identical(
          object = metaDyn:::.DropID(object),
          expected = object
        )
        testthat::expect_identical(
          object = metaDyn:::.DropID(object, drop = character(length = 0)),
          expected = object
        )
        out <- metaDyn:::.DropID(object, drop = c(2, 3))
        testthat::expect_equal(
          object = unname(obj = out$converged),
          expected = c(TRUE, FALSE, FALSE)
        )
        out <- metaDyn:::.DropID(object, drop = "DTVAR_ID3")
        testthat::expect_false(object = out$converged[["DTVAR_ID3"]])
      }
    )
    testthat::test_that(
      desc = paste(text, "warnings and errors"),
      code = {
        testthat::expect_warning(
          object = out <- metaDyn:::.DropID(object, drop = "9"),
          regexp = "No entries"
        )
        testthat::expect_identical(object = out, expected = object)
        testthat::expect_error(
          object = metaDyn:::.DropID(list(), drop = 1),
          regexp = "is required"
        )
        testthat::expect_error(
          object = metaDyn:::.DropID(
            list(converged = c(TRUE, FALSE)),
            drop = 1
          ),
          regexp = "named logical vector"
        )
        testthat::expect_error(
          object = metaDyn:::.DropID(list(converged = c(a = 1)), drop = 1),
          regexp = "must be logical"
        )
      }
    )
  },
  text = "test-metaDyn-drop-id"
)
