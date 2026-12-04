## ---- test-metaDyn-meta-var-mx
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(
        text,
        "same as Meta() on coef and vcov; x and z alignment; drop"
      ),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "simStateSpace")
        set.seed(seed = 42)
        p <- 2
        sim <- simStateSpace::SimSSMVARFixed(
          n = 6,
          time = 60,
          mu0 = rep(x = 0, p),
          sigma0_l = diag(x = p),
          alpha = rep(x = 0, p),
          beta = 0.3 * diag(x = p),
          psi_l = diag(x = p)
        )
        stage1 <- suppressMessages(
          expr = fitVARMxID::FitVARMxID(
            data = as.data.frame(x = sim),
            observed = paste0("y", seq_len(length.out = p)),
            id = "id",
            center = TRUE,
            silent = TRUE
          )
        )
        ids <- names(x = stage1$converged)
        .Fit <- function(...) {
          suppressMessages(
            expr = metaDyn::MetaVARMx(
              object = stage1,
              random = FALSE,
              effects = TRUE,
              set_point = FALSE,
              int_meas = FALSE,
              int_dyn = FALSE,
              cov_meas = FALSE,
              cov_dyn = FALSE,
              seed = 42,
              silent = TRUE,
              ...
            )
          )
        }
        fit <- .Fit()
        testthat::expect_equal(object = fit$fun, expected = "MetaVARMx")
        testthat::expect_identical(
          object = is.na(x = fit$criterion),
          expected = !fit$converged
        )
        y <- stats::coef(
          object = stage1,
          mu = FALSE, alpha = FALSE, beta = TRUE,
          nu = FALSE, psi = FALSE, theta = FALSE
        )
        v <- stats::vcov(
          object = stage1,
          mu = FALSE, alpha = FALSE, beta = TRUE,
          nu = FALSE, psi = FALSE, theta = FALSE
        )
        ref <- metaDyn::Meta(
          y = y,
          v = v,
          random = FALSE,
          seed = 42,
          silent = TRUE
        )
        testthat::expect_equal(
          object = stats::coef(object = fit),
          expected = stats::coef(object = ref)
        )
        testthat::expect_equal(
          object = names(x = fit$v_adjusted),
          expected = ids
        )
        # x by name in another order equals x by position
        x <- stats::setNames(
          object = as.list(x = seq_along(along.with = ids) / 10),
          nm = ids
        )
        fit_named <- .Fit(x = rev(x = x))
        fit_position <- .Fit(x = unname(obj = x))
        testthat::expect_equal(
          object = stats::coef(object = fit_named),
          expected = stats::coef(object = fit_position),
          tolerance = 1e-6
        )
        testthat::expect_error(
          object = .Fit(x = unname(obj = x)[-1]),
          regexp = "element\\(s\\)"
        )
        fit_drop <- .Fit(drop = ids[1])
        testthat::expect_equal(
          object = length(x = fit_drop$v_adjusted),
          expected = length(x = ids) - 1
        )
        testthat::expect_error(
          object = metaDyn::MetaVARMx(object = list()),
          regexp = "inherits"
        )
      }
    )
  },
  text = "test-metaDyn-meta-var-mx"
)
