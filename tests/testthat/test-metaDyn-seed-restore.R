## ---- test-metaDyn-seed-restore
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "restores a saved state"),
      code = {
        set.seed(seed = 1)
        saved <- metaDyn:::.SeedSave()
        first <- stats::runif(n = 3)
        set.seed(seed = 999)
        metaDyn:::.SeedRestore(saved)
        testthat::expect_identical(
          object = stats::runif(n = 3),
          expected = first
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "NULL removes the state"),
      code = {
        saved <- metaDyn:::.SeedSave()
        on.exit(expr = metaDyn:::.SeedRestore(saved))
        metaDyn:::.SeedRestore(NULL)
        testthat::expect_false(
          object = exists(
            x = ".Random.seed",
            envir = globalenv(),
            inherits = FALSE
          )
        )
        testthat::expect_null(object = metaDyn:::.SeedRestore(NULL))
      }
    )
  },
  text = "test-metaDyn-seed-restore"
)
