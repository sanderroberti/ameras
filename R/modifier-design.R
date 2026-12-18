# modifier_info tracks three related but distinct concepts:
# source_vars are user-facing variables from the formula, design_vars are the
# numeric columns used by likelihoods, and parameter_names/group_labels are what
# users see in coefficients and intervals.
new_modifier_info <- function(
  source_vars = NULL,
  coding = "none",
  design_vars = NULL,
  parameter_names = NULL,
  group_labels = NULL,
  levels = NULL
) {
  list(
    source_vars = source_vars,
    coding = coding,
    design_vars = design_vars,
    parameter_names = parameter_names,
    group_labels = group_labels,
    levels = levels
  )
}


modifier_is_group_coded <- function(modifier_info) {
  identical(modifier_info$coding, "group")
}


modifier_source_vars <- function(m) {
  # Missing-data handling and keep.data = FALSE reconstruction need the
  # original user variables, not generated numeric design columns.
  info <- m$modifier_info
  if (!is.null(info$source_vars)) {
    return(info$source_vars)
  }

  m$M_names
}


parse_modifier_formula <- function(expr) {
  # An intercept in the modifier formula means reference-plus-contrast coding
  # (~ M). Removing the intercept means subgroup-specific coding (~ 0 + M or
  # ~ M - 1).
  f <- as.formula(expr, env = parent.frame())
  tt <- terms(f)
  vars <- all.vars(f)
  term_labels <- attr(tt, "term.labels")
  has_intercept <- attr(tt, "intercept") == 1

  if (!length(vars)) {
    return(new_modifier_info())
  }
  if (!identical(term_labels, vars)) {
    stop(
      "Interactions and transformed terms in modifier formulas are not ",
      "currently supported. Use only additive modifier variables, such as ",
      "modifier = ~ M1 + M2 or modifier = ~ 0 + M.",
      call. = FALSE
    )
  }

  coding <- if (has_intercept) "contrast" else "group"
  if (identical(coding, "group") && length(vars) != 1) {
    stop(
      "Subgroup-coded modifiers currently support exactly one ",
      "modifier variable.",
      call. = FALSE
    )
  }

  new_modifier_info(
    source_vars = vars,
    coding = coding,
    parameter_names = vars
  )
}


parse_legacy_modifier <- function(expr, env = parent.frame()) {
  lifecycle::deprecate_stop(
    when = "0.5.0",
    what = I("Non-formula effect-modifier syntax in `dose()`"),
    details = "Use formula modifier syntax, e.g. dose(..., modifier = ~ M1 + M2)."
  )
}


parse_modifier <- function(expr, env = parent.frame()) {
  if (is.null(expr) || identical(expr, quote(NULL))) {
    return(new_modifier_info())
  }
  if (is.call(expr) && identical(call_name(expr), "~")) {
    return(parse_modifier_formula(expr))
  }

  parse_legacy_modifier(expr, env = env)
}


encode_modifier_variable <- function(x, var) {
  # Store formula modifiers as 0/1 columns because the existing likelihoods
  # already operate on a numeric M matrix. Factors use treatment coding with
  # the first level as reference; numeric/logical modifiers remain binary-only.
  if (is.factor(x)) {
    lv <- levels(x)
    if (length(lv) < 2) {
      stop(
        "modifier variable ",
        var,
        " must have at least two levels.",
        call. = FALSE
      )
    }
    values <- sapply(lv[-1], function(level) as.integer(x == level))
    values <- as.matrix(values)
    colnames(values) <- paste0(var, "=", lv[-1])
    return(list(
      values = values,
      levels = lv,
      parameter_names = colnames(values)
    ))
  }

  if (is.logical(x)) {
    values <- matrix(as.integer(x), ncol = 1L)
    colnames(values) <- var
    return(list(
      values = values,
      levels = c("FALSE", "TRUE"),
      parameter_names = var
    ))
  }

  if (is.numeric(x) && all(!is.na(x) & x %in% c(0, 1))) {
    values <- matrix(as.numeric(x), ncol = 1L)
    colnames(values) <- var
    return(list(
      values = values,
      levels = c("0", "1"),
      parameter_names = var
    ))
  }

  stop(
    "modifier variable ",
    var,
    " must be binary numeric/logical or a factor.",
    call. = FALSE
  )
}


make_modifier_design_names <- function(data, n, existing = NULL) {
  # Generated columns are internal implementation details. Avoid reusing user
  # column names so a supplied data frame can be reconstructed unambiguously.
  if (!is.null(existing)) {
    return(existing)
  }

  out <- character(n)
  used <- colnames(data)
  for (i in seq_len(n)) {
    base <- paste0(".ameras_modifier_", i)
    nm <- base
    suffix <- 1L
    while (nm %in% c(used, out)) {
      suffix <- suffix + 1L
      nm <- paste0(base, "_", suffix)
    }
    out[i] <- nm
  }
  out
}


# Formula modifiers may need generated numeric columns before the existing
# likelihood code can use them. Return the augmented data, the completed
# modifier metadata, and the generated column names separately so callers do not
# have to infer those pieces from a single "design" object.
prepare_modifier_inputs <- function(data, modifier_info) {
  if (is.null(modifier_info) || !length(modifier_info$source_vars)) {
    return(list(
      data = data,
      modifier_info = new_modifier_info(),
      design_vars = NULL
    ))
  }

  encoded <- lapply(
    modifier_info$source_vars,
    function(var) {
      x <- data[[var]]
      fitted_levels <- modifier_info$levels[[var]]
      # Use the fitted reference level even if the caller reordered levels.
      if (is.factor(x) && setequal(levels(x), fitted_levels)) {
        x <- factor(x, levels = fitted_levels)
      }
      result <- encode_modifier_variable(x, var)
      if (!is.null(fitted_levels) && !identical(result$levels, fitted_levels)) {
        stop("modifier variable ", var, " has different levels than in the fit.",
             call. = FALSE)
      }
      result
    }
  )
  names(encoded) <- modifier_info$source_vars

  n_design_vars <- sum(vapply(encoded, function(x) ncol(x$values), integer(1)))
  design_vars <- make_modifier_design_names(
    data,
    n_design_vars,
    existing = modifier_info$design_vars
  )
  conflicts <- intersect(setdiff(design_vars, modifier_info$source_vars), names(data))
  if (length(conflicts)) {
    stop("Generated modifier column(s) conflict with input columns: ",
         paste(conflicts, collapse = ", "), ". Please rename the conflicting columns.",
         call. = FALSE)
  }
  levels <- vector("list", length(modifier_info$source_vars))
  names(levels) <- modifier_info$source_vars
  parameter_names <- character(n_design_vars)

  # Formula modifiers keep source-variable names for reporting, but use
  # generated numeric columns for fitting.
  design_offset <- 0L
  for (i in seq_along(modifier_info$source_vars)) {
    var <- modifier_info$source_vars[i]
    n_cols <- ncol(encoded[[i]]$values)
    idx <- design_offset + seq_len(n_cols)
    # Assign each design column separately. Assigning a one-column matrix to a
    # data-frame column can create a matrix-valued column, which has different
    # dimensional behavior from an ordinary numeric column.
    for (j in seq_len(n_cols)) {
      data[[design_vars[idx[j]]]] <- encoded[[i]]$values[, j]
    }
    levels[[var]] <- encoded[[i]]$levels
    parameter_names[idx] <- encoded[[i]]$parameter_names
    design_offset <- design_offset + n_cols
  }

  modifier_info$design_vars <- design_vars
  modifier_info$levels <- levels
  modifier_info$parameter_names <- parameter_names

  if (modifier_is_group_coded(modifier_info)) {
    var <- modifier_info$source_vars[1]
    modifier_info$group_labels <- paste0(var, "=", levels[[var]])
  }

  list(data = data, modifier_info = modifier_info, design_vars = design_vars)
}


modifier_display_names <- function(data, M = NULL, modifier_info = NULL) {
  if (is.null(M)) {
    return(NULL)
  }
  if (!is.null(modifier_info$parameter_names)) {
    return(modifier_info$parameter_names)
  }

  names(data[, M, drop = FALSE])
}


modifier_dose_names <- function(
  doseRRmod,
  deg,
  data,
  M = NULL,
  modifier_info = NULL
) {
  if (is.null(M)) {
    if (identical(doseRRmod, "LINEXP")) {
      return(c("dose_linear", "dose_exponential"))
    }
    return(c("dose", "dose_squared")[seq_len(deg)])
  }

  if (modifier_is_group_coded(modifier_info)) {
    # Group-coded names are reported directly as subgroup effects. Internally
    # the likelihood still receives the equivalent reference/contrast
    # parameterization.
    labs <- modifier_info$group_labels
    components <- if (identical(doseRRmod, "LINEXP")) {
      c("dose_linear", "dose_exponential")
    } else {
      c("dose", "dose_squared")[seq_len(deg)]
    }
    return(unlist(
      lapply(labs, function(lab) paste0(components, "[", lab, "]")),
      use.names = FALSE
    ))
  }

  m_names <- modifier_display_names(data, M, modifier_info)
  if (identical(doseRRmod, "LINEXP")) {
    return(c(
      c("dose_linear", "dose_exponential"),
      paste0("dose_linear:", m_names),
      paste0("dose_exponential:", m_names)
    ))
  }

  out <- c("dose", "dose_squared")[seq_len(deg)]
  out <- c(out, paste0("dose:", m_names))
  if (deg == 2) {
    out <- c(out, paste0("dose_squared:", m_names))
  }
  out
}


modifier_dose_design <- function(data, dose.col, model) {
  dose <- data[, dose.col]
  basis <- if (identical(model$doseRRmod, "LINEXP")) {
    cbind(dose, dose)
  } else if (model$deg == 2) {
    cbind(dose, dose^2)
  } else {
    matrix(dose, ncol = 1L)
  }
  design <- basis
  if (!is.null(model$M)) {
    modifiers <- as.matrix(data[, model$M, drop = FALSE])
    if (modifier_is_group_coded(model$modifier_info)) {
      groups <- cbind(1 - rowSums(modifiers), modifiers)
      design <- do.call(cbind, lapply(seq_len(ncol(groups)), function(j) {
        sweep(basis, 1, groups[, j], "*")
      }))
    } else {
      design <- do.call(cbind, c(list(basis), lapply(seq_len(ncol(basis)), function(j) {
        sweep(modifiers, 1, basis[, j], "*")
      })))
    }
  }
  colnames(design) <- modifier_dose_names(
    model$doseRRmod, model$deg, data, model$M, model$modifier_info
  )
  design
}


modifier_reported_to_internal_params <- function(
  params,
  family,
  X = NULL,
  M = NULL,
  deg = 1,
  modifier_info = NULL,
  Y = NULL,
  data = NULL
) {
  if (!modifier_is_group_coded(modifier_info) || is.null(M)) {
    return(params)
  }

  # BMA priors and some downstream helpers still use the legacy
  # reference-plus-contrast parameterization. Subgroup-coded fits report most
  # outputs as direct subgroup effects, so map only when a caller explicitly
  # needs the internal contrast block.
  intercept <- as.integer(!(family %in% c("prophaz", "clogit")))
  x_len <- length(X)
  n_modifier_cols <- length(M)
  n_groups <- length(modifier_info$group_labels)
  if (!n_groups) {
    n_groups <- n_modifier_cols + 1L
  }
  block_size <- intercept + x_len + deg + n_modifier_cols * deg
  if (identical(family, "gaussian")) {
    block_size <- block_size + 1L
  }
  n_blocks <- 1L
  if (identical(family, "multinomial")) {
    n_blocks <- length(levels(data[, Y])) - 1L
    block_size <- 1L + x_len + n_groups * deg
  }

  out <- params
  for (block in seq_len(n_blocks)) {
    offset <- (block - 1L) * block_size
    dose_pos <- offset + intercept + x_len + seq_len(n_groups * deg)
    group_effects <- matrix(
      params[dose_pos],
      nrow = n_groups,
      ncol = deg,
      byrow = TRUE
    )
    # Match exposureRR()'s large-value guard before taking subgroup
    # differences. Otherwise Inf - finite can create a negative infinite
    # contrast even though each reported subgroup effect was lower-bounded.
    group_effects <- cap_positive_infinite_rr_params(group_effects)
    group_contrasts <- sweep(
      group_effects[-1L, , drop = FALSE],
      2,
      group_effects[1L, ],
      "-"
    )
    out[dose_pos] <- c(group_effects[1L, ], as.vector(group_contrasts))
  }

  out
}


modifier_internal_to_reported_sample_matrix <- function(
  samples,
  family,
  X = NULL,
  M = NULL,
  deg = 1,
  modifier_info = NULL,
  Y = NULL,
  data = NULL
) {
  if (!modifier_is_group_coded(modifier_info) || is.null(M)) {
    return(as.matrix(samples))
  }

  # BMA samples are drawn on the internal reference/contrast scale because the
  # NIMBLE model is unchanged. Reported subgroup-coded fits need the inverse
  # mapping: reference effect, then each non-reference subgroup effect equals
  # reference + contrast.
  samples <- as.matrix(samples)
  out <- samples
  intercept <- as.integer(!(family %in% c("prophaz", "clogit")))
  x_len <- length(X)
  n_modifier_cols <- length(M)
  n_groups <- length(modifier_info$group_labels)
  if (!n_groups) {
    n_groups <- n_modifier_cols + 1L
  }
  block_size <- intercept + x_len + deg + n_modifier_cols * deg
  if (identical(family, "gaussian")) {
    block_size <- block_size + 1L
  }
  n_blocks <- 1L
  if (identical(family, "multinomial")) {
    n_blocks <- length(levels(data[, Y])) - 1L
    block_size <- 1L + x_len + deg + n_modifier_cols * deg
  }

  for (block in seq_len(n_blocks)) {
    offset <- (block - 1L) * block_size
    dose_pos <- offset + intercept + x_len + seq_len(n_groups * deg)
    internal_effects <- samples[, dose_pos, drop = FALSE]
    reference <- internal_effects[, seq_len(deg), drop = FALSE]
    reported_effects <- matrix(
      NA_real_,
      nrow = nrow(samples),
      ncol = n_groups * deg
    )
    reported_effects[, seq_len(deg)] <- reference

    for (group in seq_len(n_modifier_cols)) {
      for (component in seq_len(deg)) {
        internal_col <- deg + (component - 1L) * n_modifier_cols + group
        reported_col <- group * deg + component
        reported_effects[, reported_col] <-
          reference[, component] + internal_effects[, internal_col]
      }
    }

    out[, dose_pos] <- reported_effects
  }

  out
}


make_modifier_loglik_transform <- function(
  transform = NULL,
  modifier_info = NULL,
  family,
  X = NULL,
  M = NULL,
  deg = 1,
  Y = NULL,
  data = NULL
) {
  if (!modifier_is_group_coded(modifier_info)) {
    return(transform)
  }

  function(params, ...) {
    # User/default transforms act on the reported subgroup parameter scale.
    # The low-level likelihoods receive modifier_info and evaluate subgroup
    # effects directly, avoiding unstable reference/contrast cancellation.
    if (!is.null(transform)) {
      params <- transform(params = params, ...)
    }
    params
  }
}


err_default_transform_settings <- function(
  family,
  X = NULL,
  M = NULL,
  deg = 1,
  modifier_info = NULL,
  Y = NULL,
  data = NULL,
  lowlimit
) {
  # Return the index.t/lowlimit pair for the default ERR transformation. These
  # values are passed directly to make_transform() and make_transform.jacobian().
  # For group-coded ERR models, bounds apply to each reported subgroup effect.
  # This keeps default transformations on the same scale users see in coef().
  intercept <- as.integer(!(family %in% c("prophaz", "clogit")))
  x_len <- length(X)
  m_len <- length(M)
  block_size <- intercept + x_len + deg + m_len * deg
  if (identical(family, "gaussian")) {
    block_size <- block_size + 1L
  }
  n_blocks <- 1L
  if (identical(family, "multinomial")) {
    n_blocks <- length(levels(data[, Y])) - 1L
    block_size <- 1L + x_len + deg + m_len * deg
  }

  if (modifier_is_group_coded(modifier_info)) {
    n_groups <- length(modifier_info$group_labels)
    within_block <- x_len + intercept + seq_len(n_groups * deg)
    lowlimit <- rep(lowlimit, n_groups)
  } else {
    within_block <- x_len + intercept + seq_len(deg)
  }

  index <- do.call(
    "c",
    lapply(seq_len(n_blocks), function(block) {
      (block - 1L) * block_size + within_block
    })
  )

  list(
    index.t = index,
    lowlimit = rep(lowlimit, n_blocks)
  )
}


linexp_default_transform_settings <- function(
  family,
  X = NULL,
  M = NULL,
  deg = 2,
  modifier_info = NULL,
  Y = NULL,
  data = NULL,
  lowlimit = 0
) {
  # Return the index.t/lowlimit pair for the default LINEXP transformation.
  # LINEXP only constrains the linear component. With subgroup coding, each
  # subgroup gets its own constrained linear component.
  intercept <- as.integer(!(family %in% c("prophaz", "clogit")))
  x_len <- length(X)
  m_len <- length(M)
  block_size <- intercept + x_len + deg + m_len * deg
  n_blocks <- 1L
  if (identical(family, "multinomial")) {
    n_blocks <- length(levels(data[, Y])) - 1L
    block_size <- 1L + x_len + deg + m_len * deg
  }

  within_block <- x_len + intercept + 1L
  if (modifier_is_group_coded(modifier_info)) {
    n_groups <- length(modifier_info$group_labels)
    within_block <- x_len + intercept + seq(1L, by = deg, length.out = n_groups)
    lowlimit <- rep(lowlimit, n_groups)
  }

  index <- do.call(
    "c",
    lapply(seq_len(n_blocks), function(block) {
      (block - 1L) * block_size + within_block
    })
  )

  list(
    index.t = index,
    lowlimit = rep(lowlimit, n_blocks)
  )
}
