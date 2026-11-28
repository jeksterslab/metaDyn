## ---- test-metaDyn-seed-save
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "returns the current state"),
      code = {
        set.seed(seed = 1)
        testthat::expect_identical(
          object = metaDyn:::.SeedSave(),
          expected = get(x = ".Random.seed", envir = globalenv())
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "NULL when the generator is unused"),
      code = {
        saved <- metaDyn:::.SeedSave()
        on.exit(expr = metaDyn:::.SeedRestore(saved))
        rm(list = ".Random.seed", envir = globalenv())
        testthat::expect_null(object = metaDyn:::.SeedSave())
      }
    )
  },
  text = "test-metaDyn-seed-save"
)
