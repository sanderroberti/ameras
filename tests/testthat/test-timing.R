test_that("method timing combines fit and CI phases", {
  fit <- ameras:::new_runtime_phase(cpu = 1.2, elapsed = 5)
  ci <- ameras:::new_runtime_phase(cpu = 0.3, elapsed = 2)

  timing <- ameras:::new_method_timing(fit = fit, ci = ci)

  expect_equal(timing$fit$cpu, 1.2)
  expect_equal(timing$ci$cpu, 0.3)
  expect_equal(timing$total$cpu, 1.5)
  expect_equal(timing$total$elapsed, 7)
  expect_identical(ameras:::format_runtime(timing$total$cpu), "1.5 seconds")
})

test_that("runtime formatting handles unit boundaries and unavailable timings", {
  seconds <- c(
    0, 42.34, 59.94, 59.96, 60, 192.34, 3599.96, 3600, 8048.2,
    86400, NA_real_, Inf
  )

  expect_identical(
    vapply(seconds, ameras:::format_runtime, character(1)),
    c(
      "0 seconds", "42.3 seconds", "59.9 seconds", "1 min 0 s", "1 min 0 s",
      "3 min 12.3 s", "1 h 0 min 0 s", "1 h 0 min 0 s", "2 h 14 min 8.2 s",
      "24 h 0 min 0 s", "NA seconds", "Inf seconds"
    )
  )
})

test_that("CI timing replaces previous CI timing instead of accumulating", {
  method_fit <- list(
    timing = ameras:::new_method_timing(
      fit = ameras:::new_runtime_phase(cpu = 1, elapsed = 10),
      ci = ameras:::new_runtime_phase(cpu = 4, elapsed = 40)
    )
  )

  updated <- ameras:::set_ci_timing(
    method_fit,
    ameras:::new_runtime_phase(cpu = 0.25, elapsed = 3)
  )

  expect_equal(updated$timing$fit$cpu, 1)
  expect_equal(updated$timing$ci$cpu, 0.25)
  expect_equal(updated$timing$total$cpu, 1.25)
  expect_false("runtime" %in% names(updated))
})

test_that("CI timing upgrades legacy runtime-only method results", {
  updated <- ameras:::set_ci_timing(
    list(runtime = "1 seconds"),
    ameras:::new_runtime_phase(cpu = 0.25, elapsed = 3)
  )

  expect_equal(updated$timing$fit$cpu, 1)
  expect_equal(updated$timing$ci$cpu, 0.25)
  expect_equal(updated$timing$total$cpu, 1.25)
  expect_false("runtime" %in% names(updated))
})

test_that("summary uses structured timing when available", {
  object <- ameras:::new_amerasfit(list(
    call = quote(ameras(Y ~ dose(D), data = dat)),
    num.rows = 1,
    num.realizations = 1,
    RC = list(
      coefficients = c(a = 1),
      sd = c(a = 0.1),
      vcov = matrix(0.01, dimnames = list("a", "a")),
      runtime = "99 seconds",
      timing = ameras:::new_method_timing(
        fit = ameras:::new_runtime_phase(cpu = 1.2, elapsed = 10),
        ci = ameras:::new_runtime_phase(cpu = 0.3, elapsed = 2)
      )
    )
  ))

  summ <- summary(object)

  expect_named(summ$runtime_table, c("Method", "Fit", "CI", "Total"))
  expect_equal(summ$runtime_table$Fit, 1.2)
  expect_equal(summ$runtime_table$CI, 0.3)
  expect_equal(summ$runtime_table$Total, 1.5)
  expect_equal(summ$total_runtime_seconds, 1.5)
})

test_that("printed runtime totals use readable units and retain numeric seconds", {
  object <- ameras:::new_amerasfit(list(
    call = quote(ameras(Y ~ dose(D), data = dat)),
    num.rows = 1,
    num.realizations = 1,
    RC = list(
      coefficients = c(a = 1),
      sd = c(a = 0.1),
      vcov = matrix(0.01, dimnames = list("a", "a")),
      timing = ameras:::new_method_timing(
        fit = ameras:::new_runtime_phase(cpu = 0.342000000000012)
      )
    )
  ))

  # The stored numeric total can contain floating-point noise, but printed
  # output should use the same rounded display as the legacy runtime string.
  fit_output <- capture.output(print(object))
  summary_output <- capture.output(print(summary(object)))

  expect_true(any(grepl(
    "Total CPU runtime: 0.3 seconds",
    fit_output,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Total CPU runtime: 0.3 seconds",
    summary_output,
    fixed = TRUE
  )))
  expect_false(any(grepl("0.342000000000012", fit_output, fixed = TRUE)))
  expect_false(any(grepl("0.342000000000012", summary_output, fixed = TRUE)))

  object$RC$timing <- ameras:::new_method_timing(
    fit = ameras:::new_runtime_phase(cpu = 8048.24)
  )
  summ <- summary(object)
  for (output in list(capture.output(print(object)), capture.output(print(summ)))) {
    expect_true(any(grepl(
      "Total CPU runtime: 2 h 14 min 8.2 s", output, fixed = TRUE
    )))
    expect_true(any(grepl(
      "CPU runtime in seconds by method:", output, fixed = TRUE
    )))
  }
  expect_identical(summ$total_runtime_seconds, 8048.24)
  expect_identical(
    summ$runtime_table[c("Fit", "CI", "Total")],
    data.frame(Fit = 8048.24, CI = 0, Total = 8048.24)
  )
})

test_that("summary falls back to legacy runtime strings", {
  object <- ameras:::new_amerasfit(list(
    call = quote(ameras(Y ~ dose(D), data = dat)),
    num.rows = 1,
    num.realizations = 1,
    RC = list(
      coefficients = c(a = 1),
      sd = c(a = 0.1),
      vcov = matrix(0.01, dimnames = list("a", "a")),
      runtime = "2 seconds"
    )
  ))

  summ <- summary(object)

  expect_named(summ$runtime_table, c("Method", "Runtime"))
  expect_equal(summ$runtime_table$Runtime, 2)
  expect_equal(summ$total_runtime_seconds, 2)
})

test_that("confint records CI timing for sample-based intervals", {
  object <- ameras:::new_amerasfit(list(
    call = quote(ameras(Y ~ dose(D), data = dat, methods = "FMA")),
    num.rows = 3,
    num.realizations = 1,
    FMA = list(
      coefficients = c(a = 1),
      sd = c(a = 0.1),
      vcov = matrix(0.01, dimnames = list("a", "a")),
      samples = data.frame(a = c(0.8, 1, 1.2)),
      timing = ameras:::new_method_timing(
        fit = ameras:::new_runtime_phase(cpu = 1, elapsed = 2)
      )
    )
  ))

  out <- suppressMessages(add_confint(object, type = "percentile"))

  expect_named(out$FMA$CI, c("lower", "upper"))
  expect_equal(out$FMA$timing$fit$cpu, 1)
  expect_true(out$FMA$timing$ci$cpu >= 0)
  expect_equal(
    out$FMA$timing$total$cpu,
    out$FMA$timing$fit$cpu + out$FMA$timing$ci$cpu
  )
  expect_false("runtime" %in% names(out$FMA))
})
