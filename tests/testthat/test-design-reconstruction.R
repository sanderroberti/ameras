design_test_data <- function() {
  i <- seq_len(80)
  D <- seq(0.1, 1.8, length.out = length(i))
  X <- cos(i / 7)
  group <- factor(rep(c("A", "B"), 40))
  data.frame(
    D = D, X = X, group = group, Z = sin(i / 3),
    Y = 1.5 + 0.8 * D - 0.4 * X + 0.15 * sin(i * 0.9) + 0.5 * (group == "B")
  )
}

test_that("generated covariates cannot silently reuse other input columns", {
  dat <- design_test_data()
  dat$groupB <- dat$X
  dat[["X:Z"]] <- dat$Z
  dat[["I(X^2)"]] <- dat$X
  dat[["splines::ns(X, df = 2)1"]] <- dat$Z
  expect_error(ameras(Y ~ dose(D) + group, dat), "groupB.*rename")
  expect_error(ameras(Y ~ dose(D) + X:Z, dat), "X:Z.*rename")
  expect_error(ameras(Y ~ dose(D) + I(X^2), dat), "I\\(X\\^2\\).*rename")
  expect_error(ameras(Y ~ dose(D) + group + groupB, dat), "groupB.*rename")
  expect_error(ameras(Y ~ dose(D) + splines::ns(X, df = 2), dat),
               "splines::ns.*rename")

  duplicate <- dat[1:5]
  duplicate$g <- factor(duplicate$group, labels = c("roupA", "roupB"))
  expect_error(ameras(Y ~ dose(D) + g + group, duplicate), "groupB.*rename")

  # A directly specified numeric column is still an ordinary covariate.
  fit <- suppressMessages(ameras(Y ~ dose(D) + groupB, dat))
  reference <- suppressMessages(ameras(Y ~ dose(D) + X, dat))
  expect_identical(unname(coef(fit)), unname(coef(reference)))
  expect_equal(coef(fit)[["groupB"]], coef(lm(Y ~ D + groupB, dat))[["groupB"]],
               tolerance = 1e-4)
  fit <- suppressMessages(ameras(Y ~ dose(D) + group, dat[1:5], keep.data = FALSE))
  expect_error(residuals(fit, data = dat), "groupB.*rename")
})

test_that("a subtracted covariate does not enter the fitted model", {
  dat <- design_test_data()
  plain <- suppressMessages(ameras(Y ~ dose(D), dat))
  subtracted <- suppressMessages(ameras(Y ~ dose(D) - X, dat))
  expect_identical(coef(subtracted), coef(plain))
  expect_identical(residuals(subtracted), residuals(plain))
  grouped <- suppressMessages(ameras(Y ~ (dose(D) + X), dat))
  additive <- suppressMessages(ameras(Y ~ dose(D) + X, dat))
  expect_identical(coef(grouped), coef(additive))
})

test_that("reordered data preserve inference without changing the saved fit", {
  dat <- design_test_data()
  dat$X[2] <- NA
  fit <- suppressMessages(ameras(Y ~ dose(D) + X, dat, keep.data = FALSE,
                                 na.action = na.omit))
  original <- fit$model
  reordered <- data.frame(extra = dat$Z, dat[c("D", "Y", "X")])
  expected <- suppressMessages(confint(fit, data = dat))
  expect_true(all(is.finite(expected)))
  expect_equal(residuals(fit, data = reordered), residuals(fit, data = dat))
  expect_equal(dose_lrt(fit, data = reordered), dose_lrt(fit, data = dat))
  expect_equal(convergence(fit, recompute = TRUE, data = reordered),
               convergence(fit, recompute = TRUE, data = dat))
  attached <- suppressMessages(add_confint(fit, data = reordered))
  expect_equal(unname(as.matrix(attached$RC$CI[, c("lower", "upper")])),
               unname(expected))
  expect_identical(attached$model, original)
  expect_identical(fit$model, original)
  expect_null(fit$RC$CI)
  expect_error(residuals(fit, data = transform(dat, X = factor(X > 0))),
               "different covariates")

  # Older fits can recover covariate names from their formula.
  old <- fit
  old$model$X_names <- old$model$X_design_info <- NULL
  expect_equal(residuals(old, data = dat[c("X", "D", "Y")]),
               residuals(fit, data = dat))
})

test_that("reconstruction uses fitted factor coding and modifier columns", {
  dat <- design_test_data()
  dat$M <- factor(rep(c("low", "low", "high", "high"), 20))
  fit <- suppressMessages(ameras(
    Y ~ dose(D, modifier = ~ 0 + M) + group + splines::ns(X, df = 2),
    data = dat, keep.data = FALSE
  ))
  reordered <- dat[c("Y", "M", "D", "group", "X")]
  reordered$M <- relevel(reordered$M, "low")
  reordered$group <- relevel(reordered$group, "B")
  expect_equal(residuals(fit, data = reordered), residuals(fit, data = dat))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(fit, data = reordered, ask = FALSE), fit)

  levels(reordered$M) <- c("low", "new")
  expect_error(residuals(fit, data = reordered), "M.*level")
  bad <- dat
  levels(bad$group) <- c("A", "new")
  expect_error(residuals(fit, data = bad), "group.*level")
  bad <- dat
  bad[[fit$model$modifier_info$design_vars[1]]] <- bad$Z
  expect_error(residuals(fit, data = bad), "modifier.*rename")
})
