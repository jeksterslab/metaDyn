## ---- test-metaDyn-openmx-check
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      paste(text, "attached"),
      {
        testthat::expect_true(
          metaDyn:::.CheckOpenMx()
        )
      }
    )
    testthat::test_that(
      paste(text, "loaded but not attached"),
      {
        testthat::skip_on_cran()
        out <- suppressWarnings(
          system2(
            command = file.path(R.home(component = "bin"), "Rscript"),
            args = c(
              "-e",
              shQuote(
                string = paste0(
                  "out <- tryCatch(metaDyn:::.CheckOpenMx(), ",
                  "error = function(e) conditionMessage(e)); ",
                  "cat(out)"
                )
              )
            ),
            stdout = TRUE,
            stderr = FALSE
          )
        )
        testthat::expect_true(
          any(grepl(pattern = "OpenMx must be attached", x = out))
        )
      }
    )
  },
  text = "test-metaDyn-openmx-check"
)
