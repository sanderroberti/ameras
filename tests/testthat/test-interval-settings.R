test_that("HPD intervals honor their level for FMA and BMA sample shapes", {
  samples <- cbind(dose = qnorm(seq(0.001, 0.999, length.out = 1001)))
  for (method in c("FMA", "BMA")) {
    for (multiple_chains in c(FALSE, TRUE)) {
      method_fit <- list(coefficients = c(dose = 0), samples = samples,
                         timing = ameras:::new_method_timing())
      if (method == "BMA" && multiple_chains) {
        method_fit$samples <- list(samples[1:500, , drop = FALSE], samples[501:1001, , drop = FALSE])
      }
      fit <- ameras:::new_amerasfit(setNames(list(method_fit), method))
      for (level in c(0.8, 0.9, 0.95)) {
        expected <- coda::HPDinterval(coda::as.mcmc(samples), prob = level)
        bounds <- confint(fit, type = "hpd", level = level)
        attached <- add_confint(fit, type = "hpd", level = level)
        expect_equal(unname(bounds), unname(expected), ignore_attr = TRUE)
        expect_equal(as.numeric(attached[[method]]$CI[1, ]), as.numeric(expected[1, ]))
      }
    }
  }
})

test_that("constrained optimizations retain controls for the free parameters", {
  ctl <- list(parscale = c(1, 2, 3, 4), ndeps = (1:4) * 1e-4, reltol = 1e-10)
  expect_identical(
    ameras:::subset_optim_control(ctl, c(1L, 4L)),
    list(parscale = c(1, 4), ndeps = c(1, 4) * 1e-4, reltol = 1e-10)
  )
  expect_identical(ameras:::subset_optim_control(list(), 1L), list())
})

test_that("profile and dose tests accept full-length optimizer controls", {
  dat <- transform_contract_data()
  dat$Y <- dat$Y + 0.3 * dat$D1^2
  for (method in c("BFGS", "Nelder-Mead")) {
    ctl <- list(reltol = 1e-10, parscale = rep(1, 4), ndeps = rep(0.001, 4))
    fit <- suppressMessages(ameras(Y ~ dose(D1:D2, deg = 2), dat,
                                  optim.method = method, control = ctl))
    reference <- fit
    reference$model$control <- list(reltol = 1e-10)
    ci <- suppressMessages(confint(fit))
    expect_true(all(is.finite(ci)))
    expect_equal(ci, suppressMessages(confint(reference)))
    expect_equal(dose_lrt(fit), dose_lrt(reference))
    expect_identical(fit$model$control, ctl)
  }
})

test_that("default profile selection excludes similarly named covariates", {
  dat <- transform_contract_data()
  dat$dose_rate <- cos(seq_len(nrow(dat)))
  fit <- suppressMessages(ameras(Y ~ dose(D1:D2) + dose_rate, dat))
  expect_identical(rownames(suppressMessages(confint(fit))), "dose")
  expect_identical(rownames(suppressMessages(confint(fit, parm = "dose_rate"))),
                   "dose_rate")
  expect_identical(rownames(suppressMessages(confint(fit, parm = "all"))),
                   names(coef(fit)))
  # A covariate can even match the name of a dose term from a different model.
  dat$dose_squared <- dat$dose_rate
  linear <- suppressMessages(ameras(Y ~ dose(D1:D2) + dose_squared, dat))
  expect_identical(suppressMessages(confint(linear)), suppressMessages(confint(fit)))
  expect_identical(dose_lrt(linear), dose_lrt(fit))
  expect_identical(ameras:::dose_parameter_indices(c(
    "(A (low))_dose", "(A (low))_dose_rate", "dose_squared[M=b]",
    "dose_linear:M", "dose_exponential[M=a]", "dose_age"
  )), c(1L, 3L, 4L, 5L))
})

test_that("dose selection uses the fitted layout in every multinomial block", {
  model <- list(family = "multinomial", X = 1L, M = 2L, deg = 1L)
  pars <- c("(Intercept)", "dose_linear", "dose", "dose:M")
  labels <- c(paste0("(A (low))_", pars), paste0("(B)_", pars))
  expect_identical(ameras:::dose_parameter_indices(labels, model), c(3L, 4L, 7L, 8L))
})

test_that("profile calculations preserve explicit and effective default controls", {
  dat <- transform_contract_data()
  default <- suppressMessages(ameras(Y ~ dose(D1:D2), data = dat))
  explicit <- suppressMessages(ameras(Y ~ dose(D1:D2), data = dat, control = list(reltol = 1e-10)))
  empty <- suppressMessages(ameras(Y ~ dose(D1:D2), data = dat, control = list()))
  expect_identical(default$model$control, list(reltol = 1e-10))
  expect_identical(empty$model$control, list())
  expected <- suppressMessages(confint(explicit, type = "proflik"))
  expect_equal(suppressMessages(confint(default, type = "proflik")), expected)
  for (missing in c(FALSE, TRUE)) {
    old <- default
    old$model$control <- NULL
    if (!missing) old$model["control"] <- list(NULL)
    expect_equal(suppressMessages(confint(old, type = "proflik")), expected)
  }

  seen <- list()
  original <- ameras:::proflik
  testthat::local_mocked_bindings(
    proflik = function(..., control) {
      seen <<- c(seen, list(control))
      original(..., control = control)
    }, .package = "ameras"
  )
  suppressMessages(confint(empty, type = "proflik"))
  expect_gt(length(seen), 0)
  expect_true(all(vapply(seen, identical, logical(1), list())))
})
