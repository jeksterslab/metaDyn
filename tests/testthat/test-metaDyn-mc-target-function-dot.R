## ---- test-metaDyn-mc-target-function-dot
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    .Targets <- function(model) {
      avail <- c(names(x = model$algebras), names(x = model$matrices))
      intersect(
        x = c(
          "alpha_vec", "gamma_vec", "beta_vec", "kappa_vec", "phi_vec",
          "omega_vec", "psi_vec", "mu_x_vec", "sigma_x_vec", "tau_sqr_vec",
          "i_sqr_vec", "direct_vec", "indirect_vec", "total_vec",
          grep(pattern = "^ie_x\\d+_y\\d+_z\\d+$", x = avail, value = TRUE)
        ),
        y = avail
      )
    }
    .Reference <- function(model, targets) {
      out <- lapply(
        X = targets,
        FUN = function(name) {
          c(OpenMx::mxEvalByName(name = name, model = model, compute = TRUE))
        }
      )
      names(x = out) <- targets
      out
    }
    testthat::test_that(
      desc = paste(text, "equals mxEvalByName() at the estimates and at draws"),
      code = {
        for (design in .test_designs) {
          model <- .TestFit(design = design)$output
          targets <- .Targets(model)
          pars <- stats::coef(object = model)
          f <- metaDyn:::.MCTargetFunction(
            model = model,
            targets = targets,
            pars = names(x = pars)
          )
          testthat::expect_true(object = is.function(x = f), info = design)
          set.seed(seed = 1)
          draws <- rbind(
            pars,
            matrix(
              data = pars + stats::rnorm(n = 10 * length(x = pars), sd = 0.1),
              nrow = 10,
              byrow = TRUE
            )
          )
          for (k in seq_len(length.out = nrow(x = draws))) {
            reference <- .Reference(
              model = OpenMx::omxSetParameters(
                model = model,
                labels = names(x = pars),
                values = draws[k, ]
              ),
              targets = targets
            )
            compiled <- f(draws[k, ])
            testthat::expect_identical(
              object = lapply(X = compiled, FUN = unname),
              expected = lapply(X = reference, FUN = unname),
              info = paste(design, k)
            )
          }
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "returns NULL with a reason for unsupported models"),
      code = {
        model <- .TestFit(design = "random")$output
        sub <- OpenMx::mxModel(model = model, OpenMx::mxModel(name = "sub"))
        f <- metaDyn:::.MCTargetFunction(
          model = sub,
          targets = .Targets(model),
          pars = names(x = stats::coef(object = model))
        )
        testthat::expect_false(object = is.function(x = f))
        testthat::expect_match(
          object = attr(x = f, which = "reason"),
          regexp = "submodels"
        )
        # .CIMCMeta() then uses mxEvalByName(), with a message,
        # and gives the same numbers
        fit <- .TestFit(design = "random")
        fast <- metaDyn:::.CIMCMeta(
          fit,
          alpha = 0.05,
          nrep = 20L,
          seed = 1,
          ncores = NULL
        )
        slow_fit <- fit
        slow_fit$output <- sub
        # adding the submodel modifies the fitted model,
        # so OpenMx warns that it was modified since it was run
        withCallingHandlers(
          expr = testthat::expect_message(
            object = slow <- metaDyn:::.CIMCMeta(
              slow_fit,
              alpha = 0.05,
              nrep = 20L,
              seed = 1,
              ncores = NULL
            ),
            regexp = "mxEvalByName"
          ),
          warning = function(w) {
            if (grepl(
              pattern = "modified since it was run",
              x = conditionMessage(c = w)
            )) {
              invokeRestart(r = "muffleWarning")
            }
          }
        )
        testthat::expect_identical(
          object = attr(x = fast, which = "mc")$method,
          expected = "compiled"
        )
        testthat::expect_identical(
          object = attr(x = slow, which = "mc")$method,
          expected = "mxEvalByName"
        )
        attr(x = fast, which = "mc") <- NULL
        attr(x = slow, which = "mc") <- NULL
        testthat::expect_identical(object = fast, expected = slow)
      }
    )
  },
  text = "test-metaDyn-mc-target-function-dot"
)
