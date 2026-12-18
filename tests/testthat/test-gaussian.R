set.seed(123)
data <- ameras_simulated


test_that("Gaussian fits reject exponential dose models and explain how to use deg", {
  for (f in list(Y.gaussian ~ dose(V1, model = EXP),
                 Y.gaussian ~ dose(V1, model = "EXP", deg = 2),
                 Y.gaussian ~ dose(V1, model = LINEXP),
                 Y.gaussian ~ dose(V1, model = "LINEXP", deg = 1))) {
    expect_error(ameras(f, data[1:60, ]), "model.*gaussian.*deg = 1.*deg = 2")
  }
})

test_that("only explicit ERR warns and it leaves Gaussian fits unchanged", {
  dat <- data[1:60, ]
  expect_no_warning(
    plain <- suppressMessages(ameras(Y.gaussian ~ dose(V1, deg = 2), dat))
  )
  for (f in list(Y.gaussian ~ dose(V1, model = ERR, deg = 2),
                 Y.gaussian ~ dose(V1, model = "ERR", deg = 2))) {
    expect_warning(
      fit <- suppressMessages(ameras(f, dat, family = "gaussian")),
      "model.*ERR.*ignored.*gaussian"
    )
    expect_identical(coef(fit), coef(plain))
    expect_identical(residuals(fit), residuals(plain))
  }
})

test_that("saved Gaussian fits with old model labels use the fitted polynomial", {
  i <- seq_len(60)
  D <- seq(0.1, 2, length.out = length(i))
  dat <- data.frame(D = D, X = cos(i), Y = 1 + D - 0.3 * D^2 + 0.2 * sin(i))
  for (f in list(Y ~ dose(D) + X, Y ~ dose(D, deg = 2) + X)) {
    fit <- suppressMessages(ameras(f, dat))
    # Older versions recorded the requested model despite fitting a polynomial.
    fit$model$doseRRmod <- if (fit$model$deg == 1) "EXP" else "LINEXP"
    expected <- if (fit$model$deg == 1) lm(Y ~ D + X, dat) else lm(Y ~ D + I(D^2) + X, dat)
    raw <- residuals(fit, type = "response")
    expect_equal(unname(raw), unname(residuals(expected)), tolerance = 1e-4)
    expect_equal(residuals(fit, type = "deviance"), raw)
    expect_equal(residuals(fit), raw / coef(fit)[["sigma"]])
  }
})

# Gaussian, basic model, all methods

for (method in all_methods) {
  test_that(paste("gaussian snapshot:", method), {
    skip_on_cran()

    if (method == "BMA") {
      skip_on_cran()
    }

    fit <- fit_combination(
      family = "gaussian",
      Y = "Y.gaussian",
      deg = 2,
      X = NULL,
      M = NULL,
      data = data,
      methods = method,
      niter.BMA = 5000,
      nburnin.BMA = 1000
    )
    fit <- add_confint(fit, type = c("wald.orig", "percentile"))
    expect_snapshot_value(
      coef(fit),
      tolerance = 1e-4,
      style = "deparse"
    )
    expect_snapshot_value(fit[[method]]$sd, tolerance = 1e-4, style = "deparse")
    expect_snapshot_value(fit[[method]]$CI, tolerance = 1e-4, style = "deparse")
    if (method == "BMA") {
      expect_snapshot(print_summary_snapshot(
        fit, max_rhat = 1.2, min_n_eff = 300
      ))
    } else {
      expect_snapshot(print_summary_snapshot(fit))
    }
  })
}
