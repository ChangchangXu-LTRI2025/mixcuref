mixcure_profile_model <- function(formula, data = environment(formula), init = NULL,
                                  cure_only = NULL, latency_only = NULL,
                                  k.cure = NULL, k.surv = NULL) {
  require(splines)
  require(survival)

  frame <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  response <- stats::model.response(frame)
  if (!inherits(response, "Surv") || !identical(attr(response, "type"), "right")) {
    stop("Use a right-censored Surv() response in 'formula'.", call. = FALSE)
  }
  time <- response[, 1L]
  if (!length(time) || any(!is.finite(time) | time <= 0)) {
    stop("Complete records must have positive, finite follow-up times.", call. = FALSE)
  }
  event <- response[, 2L] == 1L
  log_time <- log(time)

  terms <- attr(frame, "terms")
  design <- stats::model.matrix(terms, data = frame)
  column_count <- ncol(design)
  term_labels <- attr(terms, "term.labels")
  term_positions <- attr(design, "assign")

  term_columns <- function(selection, argument) {
    if (is.null(selection)) return(integer())
    if (!is.character(selection) || anyNA(selection)) {
      stop(sprintf("'%s' must contain formula term names.", argument), call. = FALSE)
    }
    unknown <- setdiff(selection, term_labels)
    if (length(unknown)) {
      stop(sprintf("Unknown formula term(s) in '%s': %s.",
                   argument, paste(unknown, collapse = ", ")), call. = FALSE)
    }
    which(term_positions %in% match(selection, term_labels))
  }

  validate_indices <- function(indices, argument) {
    if (is.null(indices)) return(invisible(NULL))
    if (!is.numeric(indices) || any(!is.finite(indices)) ||
        any(indices != trunc(indices) | indices < 1L | indices > column_count) ||
        anyDuplicated(indices)) {
      stop(sprintf("'%s' must contain distinct design-matrix column positions.",
                   argument), call. = FALSE)
    }
  }

  if ((length(k.cure) || length(k.surv)) && (length(cure_only) || length(latency_only))) {
    stop("Specify component-specific term names or exclusion indices, not both.", call. = FALSE)
  }
  validate_indices(k.cure, "k.cure")
  validate_indices(k.surv, "k.surv")
  cure_columns <- term_columns(cure_only, "cure_only")
  latency_columns <- term_columns(latency_only, "latency_only")
  if (length(intersect(cure_columns, latency_columns))) {
    stop("A formula term cannot appear in both 'cure_only' and 'latency_only'.", call. = FALSE)
  }

  keep_cure <- setdiff(seq_len(column_count), c(k.cure, latency_columns))
  keep_surv <- setdiff(seq_len(column_count), c(k.surv, cure_columns))
  cure_design <- design[, keep_cure, drop = FALSE]
  surv_design <- design[, keep_surv, drop = FALSE]
  if (!length(keep_cure) || !length(keep_surv)) {
    stop("Each component must retain at least one design-matrix column.", call. = FALSE)
  }
  if (any(!is.finite(design)) || qr(cure_design)$rank < length(keep_cure) ||
      qr(surv_design)$rank < length(keep_surv)) {
    stop("The retained cure and latency design matrices must be finite and full rank.", call. = FALSE)
  }

  full_shape_index <- 2L * column_count + 1L
  cure_names <- colnames(cure_design)
  surv_names <- colnames(surv_design)
  cure_index <- stats::setNames(seq_along(keep_cure), cure_names)
  surv_index <- stats::setNames(length(keep_cure) + seq_along(keep_surv), surv_names)
  parameter_names <- c(paste0("cure.", cure_names), paste0("surv.", surv_names), "alpha")
  shape_index <- length(parameter_names)
  if (is.null(init)) init <- c(rep(0, shape_index - 1L), 1)
  if (!is.numeric(init) || !length(init) %in% c(full_shape_index, shape_index) ||
      any(!is.finite(init))) {
    stop(sprintf("'init' must supply %d full-model or %d selected starting values.",
                 full_shape_index, shape_index), call. = FALSE)
  }
  if (length(init) == shape_index && setequal(names(init), parameter_names)) {
    start <- init[parameter_names]
  } else if (length(init) == full_shape_index) {
    start <- init[c(keep_cure, column_count + keep_surv, full_shape_index)]
  } else {
    start <- init
  }
  if (start[shape_index] <= 0) stop("The starting Weibull shape must be positive.", call. = FALSE)
  names(start) <- parameter_names
  baseline_start <- start
  if ("cure.(Intercept)" %in% parameter_names) {
    baseline_start["cure.(Intercept)"] <- stats::qlogis((sum(!event) + 0.5) / (length(event) + 1))
  }
  if ("surv.(Intercept)" %in% parameter_names) {
    typical_time <- stats::median(if (any(event)) log_time[event] else log_time)
    baseline_start["surv.(Intercept)"] <- -start[shape_index] * typical_time
  }
  surv_with_shape <- cbind(surv_design, log_time)

  negative_log_likelihood <- function(parameters, penalized) {
    shape <- parameters[shape_index]
    if (!all(is.finite(parameters)) || shape <= 0) return(Inf)

    cure_predictor <- drop(cure_design %*% parameters[cure_index])
    log_cure <- stats::plogis(cure_predictor, log.p = TRUE)
    log_susceptible <- stats::plogis(cure_predictor, lower.tail = FALSE, log.p = TRUE)
    log_risk <- shape * log_time + drop(surv_design %*% parameters[surv_index])
    risk <- exp(log_risk)
    if (any(!is.finite(risk))) return(Inf)

    log_event <- log_susceptible[event] + log(shape) - log_time[event] +
      log_risk[event] - risk[event]
    log_cured_censored <- log_cure[!event]
    log_susceptible_censored <- log_susceptible[!event] - risk[!event]
    log_censored <- pmax(log_cured_censored, log_susceptible_censored) +
      log1p(exp(-abs(log_cured_censored - log_susceptible_censored)))
    objective <- -sum(log_event) - sum(log_censored)
    if (!is.finite(objective)) return(Inf)
    if (!penalized) return(objective)

    # Observed information for the estimated parameters only.
    susceptible <- numeric(length(event))
    susceptible[!event] <- exp(log_susceptible_censored - log_censored)
    membership_variance <- susceptible * (1 - susceptible)
    cure_weight <- exp(log_cure + log_susceptible) - membership_variance
    cross_weight <- -risk * membership_variance
    surv_weight <- risk * (event + susceptible - risk * membership_variance)

    info_cure <- crossprod(cure_design, cure_design * cure_weight)
    info_cross <- crossprod(cure_design, surv_with_shape * cross_weight)
    info_surv <- crossprod(surv_with_shape, surv_with_shape * surv_weight)
    shape_column <- ncol(info_surv)
    info_surv[shape_column, shape_column] <-
      info_surv[shape_column, shape_column] + sum(event) / shape^2
    information <- rbind(cbind(info_cure, info_cross), cbind(t(info_cross), info_surv))
    if (any(!is.finite(information))) return(Inf)
    # A positive determinant alone also admits matrices with two negative eigenvalues.
    information_factor <- tryCatch(chol(information), error = function(e) NULL)
    if (is.null(information_factor)) return(Inf)
    objective - sum(log(diag(information_factor)))
  }

  list(cure = cure_index, latency = surv_index, shape = shape_index,
       init = start, baseline_start = baseline_start, objective = negative_log_likelihood,
       terms = term_labels)
}

mixcure_profile_fit <- function(model, pl = FALSE, init = model$init,
                                fixed = numeric(), iterlim = 200, hessian = TRUE) {
  if (!is.logical(pl) || length(pl) != 1L || is.na(pl)) {
    stop("'pl' must be TRUE or FALSE.", call. = FALSE)
  }
  parameter_names <- names(model$init)
  if (!is.numeric(init) || length(init) != length(parameter_names) || any(!is.finite(init))) {
    stop("Supply finite starting values for every estimated parameter.", call. = FALSE)
  }
  if (!is.numeric(fixed) || any(!is.finite(fixed)) ||
      (length(fixed) && (is.null(names(fixed)) || anyDuplicated(names(fixed)) ||
                         any(!names(fixed) %in% parameter_names)))) {
    stop("'fixed' must be a numeric vector named by distinct fitted parameters.", call. = FALSE)
  }
  if (setequal(names(init), parameter_names)) init <- init[parameter_names]
  names(init) <- parameter_names
  init[names(fixed)] <- fixed
  if (init[model$shape] <= 0) stop("The Weibull shape must be positive.", call. = FALSE)
  free <- setdiff(parameter_names, names(fixed))

  objective <- function(parameters, penalized) {
    values <- init
    values[free] <- parameters
    model$objective(values, penalized)
  }
  optimize <- function(parameters, penalized, calculate_hessian) {
    # Keep rejected trials finite without overflowing nlm's numerical derivatives.
    finite_trial <- function(values) {
      value <- objective(values, penalized)
      if (is.finite(value)) value else 1e20
    }
    stats::nlm(finite_trial, p = parameters, iterlim = iterlim, hessian = calculate_hessian)
  }

  start <- init[free]
  start_value <- objective(start, pl)
  if (!length(free)) {
    return(list(minimum = start_value, estimate = init, code = 1L,
                hessian = if (hessian) matrix(numeric(), 0L, 0L)))
  }
  fit <- if (is.finite(start_value)) {
    if (!pl) optimize(start, penalized = FALSE, calculate_hessian = hessian) else {
      tryCatch(optimize(start, penalized = TRUE, calculate_hessian = hessian),
               error = function(e) NULL)
    }
  }
  if (pl && (is.null(fit) || fit$code > 2L)) {
    # Constrained ML can lie outside the penalty domain. Search nearby Weibull
    # baselines and retain the best admissible fit if the first search stalled.
    ml <- if (is.finite(objective(start, FALSE))) {
      tryCatch(optimize(start, penalized = FALSE, calculate_hessian = FALSE),
               error = function(e) NULL)
    }
    anchors <- cbind(start, ml$estimate, model$init[free], model$baseline_start[free])
    shape <- match("alpha", free)
    intercept <- match("surv.(Intercept)", free)
    baseline <- expand.grid(
      anchor = seq_len(ncol(anchors)),
      shape_scale = if (is.na(shape)) 1 else c(1, 0.75, 0.5, 1.25, 1.5),
      log_hazard_shift = if (is.na(intercept)) 0 else c(0, -1, 1, -2, 2)
    )
    candidates <- anchors[, baseline$anchor, drop = FALSE]
    if (!is.na(shape)) {
      candidates[shape, ] <- candidates[shape, ] * baseline$shape_scale
      shifted <- anchors
      shifted[shape, ] <- shifted[shape, ] + 0.5
      candidates <- cbind(candidates, shifted)
    }
    if (!is.na(intercept)) {
      columns <- seq_len(nrow(baseline))
      candidates[intercept, columns] <- candidates[intercept, columns] + baseline$log_hazard_shift
    }
    candidate_values <- apply(candidates, 2L, objective, penalized = TRUE)
    # A low objective at the starting point does not guarantee the best basin.
    best <- head(order(replace(candidate_values, !is.finite(candidate_values), Inf)), 3L)
    for (candidate in best[is.finite(candidate_values[best])]) {
      retry <- tryCatch(optimize(candidates[, candidate], penalized = TRUE,
                                 calculate_hessian = hessian), error = function(e) NULL)
      if (!is.null(retry) && (is.null(fit) || retry$minimum < fit$minimum)) fit <- retry
    }
  }
  if (is.null(fit)) stop("Could not find a finite likelihood fit from the starting values.", call. = FALSE)
  fit$minimum <- objective(fit$estimate, pl)
  if (!is.finite(fit$minimum)) stop("The likelihood optimization failed.", call. = FALSE)
  init[free] <- fit$estimate
  fit$estimate <- init
  if (hessian) dimnames(fit$hessian) <- list(free, free)
  fit
}

mixcure_profile_ci <- function(model, fit, parameter, pl = FALSE,
                               level = 0.95, iterlim = 200) {
  parameter_names <- names(model$init)
  index <- if (is.character(parameter)) match(parameter, parameter_names) else parameter
  if (length(index) != 1L || !is.numeric(index) || is.na(index) ||
      index < 1L || index > length(parameter_names) || index != trunc(index)) {
    stop("'parameter' must identify one fitted parameter.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("'level' must be between zero and one.", call. = FALSE)
  }
  center <- unname(fit$estimate[index])
  cutoff <- stats::qchisq(level, df = 1L)
  variance <- tryCatch(solve(fit$hessian)[index, index], error = function(e) NA_real_)
  step <- if (is.finite(variance) && variance > 0) sqrt(variance) else max(0.01, abs(center) / 10)
  profile <- function(value) {
    fixed <- stats::setNames(value, parameter_names[index])
    constrained <- mixcure_profile_fit(model, pl = pl, init = fit$estimate, fixed = fixed,
                                      iterlim = iterlim, hessian = FALSE)
    2 * (constrained$minimum - fit$minimum) - cutoff
  }
  find_limit <- function(direction) {
    lower_bound <- if (index == model$shape && direction < 0) {
      max(.Machine$double.xmin, center * sqrt(.Machine$double.eps))
    } else -Inf
    distance <- step
    last_value <- center
    last_profile <- -cutoff
    for (attempt in seq_len(30L)) {
      value <- max(lower_bound, center + direction * distance)
      value_profile <- profile(value)
      if (value_profile >= 0) {
        ordering <- order(c(last_value, value))
        interval <- c(last_value, value)[ordering]
        values <- c(last_profile, value_profile)[ordering]
        return(stats::uniroot(profile, interval, f.lower = values[1L],
                              f.upper = values[2L], tol = sqrt(.Machine$double.eps))$root)
      }
      if (value == lower_bound) return(0)
      last_value <- value
      last_profile <- value_profile
      distance <- 2 * distance
    }
    direction * Inf
  }
  c(lower = find_limit(-1), upper = find_limit(1))
}

mixcure.penal.sep.est <- function(formula, k.cure = NULL, k.surv = NULL, data,
                                 init = NULL, pl = FALSE, iterlim = 200,
                                 cure_only = NULL, latency_only = NULL) {
  model <- mixcure_profile_model(formula, data = data, init = init, cure_only = cure_only,
                                 latency_only = latency_only, k.cure = k.cure, k.surv = k.surv)
  fit <- mixcure_profile_fit(model, pl = pl, iterlim = iterlim)

  covariance <- solve(fit$hessian)
  estimates <- fit$estimate
  se <- sqrt(diag(covariance))
  z <- estimates / se
  wald <- cbind(
    'coef' = estimates,
    'exp(coef)' = exp(estimates),
    'se(coef)' = se,
    'z' = z,
    'Pr(>|z|)' = 2 * stats::pnorm(-abs(z)),
    'LCI.95%' = estimates - 1.96 * se,
    'UCI.95%' = estimates + 1.96 * se
  )
  cure <- wald[model$cure, , drop = FALSE]
  surv <- wald[model$latency, , drop = FALSE]
  alpha <- cbind(wald[model$shape, -2L, drop = FALSE], loglik = -fit$minimum)
  rownames(cure) <- names(model$cure)
  rownames(surv) <- names(model$latency)
  rownames(alpha) <- "alpha"
  coefficient_names <- c(paste("cure.", rownames(cure)),
                         paste("surv.", rownames(surv)), "alpha")
  dimnames(covariance) <- list(coefficient_names, coefficient_names)

  structure(list(coefficients = list(cure = cure, surv = surv, alpha = alpha),
                 cov = covariance), class = c("mixcure", "list"))
}
