# These tests cover the future-aware FMA realization loop. Most checks avoid
# parallel workers so they stay portable; optional smoke tests exercise
# multisession workers when the future packages are installed off CRAN.

test_that("FMA realization mapper preserves lapply output shape", {
  out <- ameras:::fma_realization_lapply(
    1:4,
    function(i, add) i + add,
    add = 10,
    future.chunk.size.FMA = 2
  )

  expect_equal(out, lapply(1:4, function(i) i + 10))
})

test_that("FMA realization mapper can use a multisession future plan", {
  # This is a lightweight parallel smoke test. It is skipped on CRAN and when
  # the optional future packages are unavailable, but it lets CI exercise the
  # actual worker path when Suggests dependencies are installed.
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2)

  out <- ameras:::fma_realization_lapply(
    1:4,
    function(i, add) i + add,
    add = 10,
    future.chunk.size.FMA = 1
  )

  expect_equal(out, lapply(1:4, function(i) i + 10))
})

test_that("native likelihoods preserve the RNG state on parallel workers", {
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2)

  out <- expect_warning(ameras:::fma_realization_lapply(1:2, function(i) {
    seed_before <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    value <- ameras:::loglik_prophaz_rcpp(
      exit_t = c(1, 2), entry_t = c(0, 0),
      RR_entry = matrix(1, nrow = 2), RR_exit = matrix(1, nrow = 2),
      status_ord = c(1L, 1L), loglim = 1e-30
    )
    seed_after <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    list(value = as.numeric(value), rng_unchanged = identical(seed_before, seed_after))
  }, future.chunk.size.FMA = 1), NA)

  expect_equal(vapply(out, `[[`, numeric(1), "value"), rep(-log(2), 2))
  expect_true(all(vapply(out, `[[`, logical(1), "rng_unchanged")))
})

test_that("FMA fitting works with a multisession future plan", {
  # This catches the main parallelization risk: worker processes must be able
  # to see ameras' internal likelihood and optimizer helpers.
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2)

  set.seed(121)
  n <- 50
  dose <- seq(-1, 1, length.out = n)
  dat <- data.frame(
    Y = 1 + dose + rnorm(n, sd = 0.2),
    V1 = dose + rnorm(n, sd = 0.02),
    V2 = dose + rnorm(n, sd = 0.02)
  )

  fit <- suppressWarnings(
    suppressMessages(
      ameras(
        Y ~ dose(V1:V2),
        data = dat,
        family = "gaussian",
        methods = "FMA",
        MFMA = 40,
        future.chunk.size.FMA = 1
      )
    )
  )

  expect_true(length(fit$FMA$included.realizations) > 0)
  expect_named(fit$FMA$coefficients, c("(Intercept)", "dose", "sigma"))
})

test_that("FMA gives the same result with sequential and multisession plans", {
  # The realization fits should be deterministic regardless of the future plan.
  # Resetting the seed before each call makes the downstream FMA sampling step
  # comparable too; timing is intentionally ignored because it is plan-specific.
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  set.seed(122)
  n <- 70
  dose <- seq(-1, 1, length.out = n)
  dat <- data.frame(
    Y = 1 + 0.75 * dose + rnorm(n, sd = 0.2),
    V1 = dose + rnorm(n, sd = 0.02),
    V2 = dose + rnorm(n, sd = 0.02),
    V3 = dose + rnorm(n, sd = 0.02)
  )

  fit_with_plan <- function(strategy) {
    if (identical(strategy, "multisession")) {
      future::plan(future::multisession, workers = 2)
    } else {
      future::plan(future::sequential)
    }

    set.seed(123)
    suppressWarnings(
      suppressMessages(
        ameras(
          Y ~ dose(V1:V3),
          data = dat,
          family = "gaussian",
          methods = "FMA",
          unweightedFMA = TRUE,
          loglim = 0.1,
          transform = function(params, ...) {
            c(params[1], -params[2], exp(params[3]))
          },
          transform.jacobian = function(params, ...) {
            diag(c(1, -1, exp(params[3])))
          },
          inpar = c(1, -0.75, log(0.2)),
          MFMA = 120,
          future.chunk.size.FMA = 1
        )
      )
    )
  }

  sequential_fit <- fit_with_plan("sequential")
  multisession_fit <- fit_with_plan("multisession")

  expect_identical(sequential_fit$model$loglim, 0.1)
  expect_identical(multisession_fit$model$loglim, 0.1)

  expect_identical(
    multisession_fit$FMA$included.realizations,
    sequential_fit$FMA$included.realizations
  )
  expect_identical(
    multisession_fit$FMA$included.samples,
    sequential_fit$FMA$included.samples
  )
  expect_equal(multisession_fit$FMA$weights, sequential_fit$FMA$weights)
  expect_equal(
    multisession_fit$FMA$coefficients,
    sequential_fit$FMA$coefficients
  )
  expect_equal(multisession_fit$FMA$sd, sequential_fit$FMA$sd)
  expect_equal(multisession_fit$FMA$vcov, sequential_fit$FMA$vcov)
  expect_equal(multisession_fit$FMA$samples, sequential_fit$FMA$samples)
})

test_that("FMA chunk size does not change sequential fit results", {
  # Use several well-behaved Gaussian dose realizations so all realization fits
  # are valid. Resetting the seed before each call makes the FMA sampling step
  # comparable after the realization-level fits are assembled.
  set.seed(12)
  n <- 80
  dose <- seq(-1, 1, length.out = n)
  dat <- data.frame(
    Y = 1 + 0.5 * dose + rnorm(n, sd = 0.2),
    V1 = dose + rnorm(n, sd = 0.02),
    V2 = dose + rnorm(n, sd = 0.02),
    V3 = dose + rnorm(n, sd = 0.02)
  )

  fit_fma <- function(chunk_size) {
    set.seed(120)
    suppressWarnings(
      suppressMessages(
        ameras(
          Y ~ dose(V1:V3),
          data = dat,
          family = "gaussian",
          methods = "FMA",
          unweightedFMA = TRUE,
          MFMA = 120,
          future.chunk.size.FMA = chunk_size
        )
      )
    )
  }

  default_fit <- fit_fma(NULL)
  chunked_fit <- fit_fma(1)

  expect_identical(
    chunked_fit$FMA$included.realizations,
    default_fit$FMA$included.realizations
  )
  expect_equal(chunked_fit$FMA$weights, default_fit$FMA$weights)
  expect_equal(chunked_fit$FMA$coefficients, default_fit$FMA$coefficients)
  expect_equal(chunked_fit$FMA$sd, default_fit$FMA$sd)
  expect_equal(chunked_fit$FMA$vcov, default_fit$FMA$vcov)
  expect_equal(chunked_fit$FMA$samples, default_fit$FMA$samples)
})
