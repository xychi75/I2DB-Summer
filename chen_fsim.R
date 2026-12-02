# Chen-style functional single-index (FSIR) model fitting.
# X and beta share an FPCA eigenbasis; the index is the score inner product
# eta = xi %*% b (no trapezoidal curve integral).

chen_fsim_config <- list(
  kernel = "epanechnikov",
  denominator_cutoff = 0.10,
  bandwidth_multipliers = c(0.50, 0.75, 1.00, 1.50, 2.00),
  n_starts = 5L,
  optimizer_maxit = 400L,
  optimizer_reltol = 1e-7,
  fpca_fve = 0.99,
  fpca_max_k = 20L
)

assert_namespace <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Package '", package, "' is required but is not installed.", call. = FALSE)
  }
}

make_Ly_Lt <- function(X, tgrid) {
  list(
    Ly = lapply(seq_len(nrow(X)), function(i) as.numeric(X[i, ])),
    Lt = rep(list(tgrid), nrow(X))
  )
}

fpca_index <- function(scores, b) {
  scores <- as.matrix(scores)
  b <- as.numeric(b)
  if (ncol(scores) != length(b)) {
    stop("ncol(scores) must equal length(b).")
  }
  as.numeric(scores %*% b)
}

reconstruct_beta <- function(coefficients, basis_matrix) {
  if (length(coefficients) != ncol(basis_matrix)) {
    stop("Coefficient length must equal the number of basis functions.")
  }
  as.numeric(basis_matrix %*% coefficients)
}

predict_fpca_scores <- function(fpca_fit, X_new, tgrid, K) {
  data_list <- make_Ly_Lt(X_new, tgrid)
  pred <- predict(fpca_fit, data_list$Ly, data_list$Lt, K = K)
  scores <- as.matrix(pred$scores)
  if (ncol(scores) < K) {
    stop("predict(FPCA) returned fewer than K score columns.")
  }
  scores[, seq_len(K), drop = FALSE]
}

fit_fpca_basis <- function(X_train, tgrid, fve = 0.99, max_k = 20L) {
  assert_namespace("fdapace")
  data_list <- make_Ly_Lt(X_train, tgrid)
  maximum_k <- max(1L, min(as.integer(max_k), nrow(X_train) - 1L, length(tgrid) - 1L))

  fpca_fit <- fdapace::FPCA(
    Ly = data_list$Ly,
    Lt = data_list$Lt,
    optns = list(
      dataType = "Dense",
      methodSelectK = "FVE",
      FVEthreshold = fve,
      maxK = maximum_k,
      userBwCov = NULL,
      userBwMu = NULL
    )
  )

  work_grid <- if (!is.null(fpca_fit$workGrid)) as.numeric(fpca_fit$workGrid) else tgrid
  phi <- fpca_fit$phi
  if (is.null(phi)) {
    stop("fdapace::FPCA did not return eigenfunctions in fit$phi.")
  }
  phi <- as.matrix(phi)

  if (nrow(phi) == length(work_grid)) {
    basis_work <- phi
  } else if (ncol(phi) == length(work_grid)) {
    basis_work <- t(phi)
  } else {
    stop("Could not match FPCA eigenfunction dimensions to the work grid.")
  }

  K <- ncol(basis_work)
  if (is.null(fpca_fit$xiEst)) {
    stop("fdapace::FPCA did not return scores in fit$xiEst.")
  }
  train_scores <- as.matrix(fpca_fit$xiEst)
  if (ncol(train_scores) < K) {
    stop("xiEst has fewer columns than the number of eigenfunctions.")
  }
  train_scores <- train_scores[, seq_len(K), drop = FALSE]

  same_grid <- length(work_grid) == length(tgrid) &&
    max(abs(work_grid - tgrid)) <= .Machine$double.eps^0.5
  if (same_grid) {
    basis_on_grid <- basis_work
  } else {
    basis_on_grid <- as.matrix(vapply(
      seq_len(K),
      function(k) {
        stats::approx(x = work_grid, y = basis_work[, k], xout = tgrid, rule = 2)$y
      },
      numeric(length(tgrid))
    ))
  }

  list(
    method = "FPCA",
    fit = fpca_fit,
    tgrid = tgrid,
    basis = basis_on_grid,
    K = K,
    train_scores = train_scores
  )
}

kernel_values <- function(u, kernel = "epanechnikov") {
  if (kernel == "epanechnikov") {
    return(0.75 * (1 - u^2) * (abs(u) <= 1))
  }
  if (kernel == "gaussian") {
    return(exp(-0.5 * u^2))
  }
  stop("Unsupported kernel: ", kernel)
}

normalize_direction <- function(direction, tolerance = 1e-12) {
  norm_value <- sqrt(sum(direction^2))
  if (!is.finite(norm_value) || norm_value <= tolerance) {
    return(NULL)
  }
  direction / norm_value
}

orient_direction <- function(direction, tolerance = 1e-10) {
  nonzero <- which(abs(direction) > tolerance)
  if (length(nonzero) > 0L && direction[nonzero[1L]] < 0) {
    direction <- -direction
  }
  direction
}

loo_kernel_predictions <- function(
    eta, y, bandwidth,
    kernel = "epanechnikov",
    denominator_cutoff = 0.10) {
  if (!is.finite(bandwidth) || bandwidth <= 0) {
    stop("bandwidth must be positive and finite.")
  }
  scaled_difference <- outer(eta, eta, "-") / bandwidth
  weights <- kernel_values(scaled_difference, kernel = kernel)
  diag(weights) <- 0
  denominator <- rowSums(weights)
  valid <- is.finite(denominator) & denominator >= denominator_cutoff
  prediction <- rep(NA_real_, length(y))
  if (any(valid)) {
    prediction[valid] <- drop(weights[valid, , drop = FALSE] %*% y) /
      denominator[valid]
  }
  list(prediction = prediction, valid = valid, denominator = denominator)
}

kernel_predict_new <- function(
    eta_train, y_train, eta_new, bandwidth,
    kernel = "epanechnikov") {
  scaled_difference <- outer(eta_new, eta_train, "-") / bandwidth
  weights <- kernel_values(scaled_difference, kernel = kernel)
  denominator <- rowSums(weights)
  prediction <- rep(NA_real_, length(eta_new))
  valid <- is.finite(denominator) & denominator > 1e-12
  if (any(valid)) {
    prediction[valid] <- drop(weights[valid, , drop = FALSE] %*% y_train) /
      denominator[valid]
  }
  if (any(!valid)) {
    for (j in which(!valid)) {
      prediction[j] <- y_train[which.min(abs(eta_train - eta_new[j]))]
    }
  }
  prediction
}

loo_objective_from_smoother <- function(y, smoother) {
  n_valid <- sum(smoother$valid)
  minimum_valid <- max(5L, ceiling(0.50 * length(y)))
  if (n_valid < minimum_valid) {
    return(1e8 + 1e6 * (minimum_valid - n_valid))
  }
  mse <- mean((y[smoother$valid] - smoother$prediction[smoother$valid])^2)
  mse + (1 - n_valid / length(y)) * stats::var(y)
}

chen_loo_objective <- function(
    direction, score_matrix, y, bandwidth, kernel, denominator_cutoff) {
  normalized <- normalize_direction(direction)
  if (is.null(normalized)) {
    return(1e12)
  }
  smoother <- loo_kernel_predictions(
    eta = fpca_index(score_matrix, normalized),
    y = y,
    bandwidth = bandwidth,
    kernel = kernel,
    denominator_cutoff = denominator_cutoff
  )
  loo_objective_from_smoother(y, smoother)
}

coordinate_initial_direction <- function(
    score_matrix, y, bandwidth, kernel, denominator_cutoff,
    grid_size = 21L) {
  K <- ncol(score_matrix)
  direction <- numeric(K)
  for (j in seq_len(K)) {
    candidate_grid <- if (j == 1L) {
      seq(0.05, 1, length.out = grid_size)
    } else {
      seq(-1, 1, length.out = grid_size)
    }
    objective_values <- vapply(candidate_grid, function(value) {
      candidate <- direction
      candidate[j] <- value
      chen_loo_objective(
        candidate, score_matrix, y, bandwidth, kernel, denominator_cutoff
      )
    }, numeric(1L))
    direction[j] <- candidate_grid[which.min(objective_values)]
  }
  normalized <- normalize_direction(direction)
  if (is.null(normalized)) {
    normalized <- rep(1 / sqrt(K), K)
  }
  normalized
}

make_initial_directions <- function(
    score_matrix, y, bandwidth, kernel, denominator_cutoff,
    n_starts, seed) {
  K <- ncol(score_matrix)
  set.seed(seed)
  coordinate_start <- coordinate_initial_direction(
    score_matrix, y, bandwidth, kernel, denominator_cutoff
  )
  linear_start <- tryCatch({
    coefficients <- stats::lm.fit(x = cbind(1, score_matrix), y = y)$coefficients[-1L]
    coefficients[!is.finite(coefficients)] <- 0
    normalize_direction(coefficients)
  }, error = function(e) NULL)
  equal_start <- rep(1 / sqrt(K), K)
  starts <- list(coordinate_start, equal_start)
  if (!is.null(linear_start)) {
    starts <- c(starts, list(linear_start))
  }
  while (length(starts) < n_starts) {
    random_start <- normalize_direction(stats::rnorm(K))
    if (!is.null(random_start)) {
      starts <- c(starts, list(random_start))
    }
  }
  starts[seq_len(max(1L, n_starts))]
}

fit_direction_fixed_bandwidth <- function(
    score_matrix, y, bandwidth,
    kernel = "epanechnikov",
    denominator_cutoff = 0.10,
    n_starts = 5L,
    optimizer_maxit = 400L,
    optimizer_reltol = 1e-7,
    seed = 1L) {
  if (!is.matrix(score_matrix)) {
    score_matrix <- as.matrix(score_matrix)
  }
  if (nrow(score_matrix) != length(y)) {
    stop("nrow(score_matrix) must equal length(y).")
  }
  if (ncol(score_matrix) < 1L) {
    stop("score_matrix must contain at least one column.")
  }

  finalize_direction <- function(direction) {
    direction <- normalize_direction(direction)
    if (is.null(direction)) {
      stop("Optimized direction has zero or non-finite norm.")
    }
    direction <- orient_direction(direction)
    eta <- fpca_index(score_matrix, direction)
    smoother <- loo_kernel_predictions(
      eta, y, bandwidth, kernel, denominator_cutoff
    )
    list(
      b = direction,
      eta = eta,
      fitted_loo = smoother$prediction,
      bandwidth = bandwidth,
      objective = loo_objective_from_smoother(y, smoother)
    )
  }

  K <- ncol(score_matrix)
  if (K == 1L) {
    out <- finalize_direction(1)
    out$convergence <- 0L
    out$optimizer_message <- "One-dimensional direction fixed at +1."
    return(out)
  }

  starts <- make_initial_directions(
    score_matrix, y, bandwidth, kernel, denominator_cutoff, n_starts, seed
  )

  objective_function <- function(raw_direction) {
    chen_loo_objective(
      raw_direction, score_matrix, y, bandwidth, kernel, denominator_cutoff
    ) + 1e-6 * (sqrt(sum(raw_direction^2)) - 1)^2
  }

  optimized <- lapply(seq_along(starts), function(start_index) {
    start <- starts[[start_index]]
    tryCatch(
      stats::optim(
        par = start, fn = objective_function, method = "Nelder-Mead",
        control = list(maxit = optimizer_maxit, reltol = optimizer_reltol)
      ),
      error = function(e) {
        list(
          par = start, value = objective_function(start),
          convergence = 999L, message = conditionMessage(e)
        )
      }
    )
  })

  objective_values <- vapply(optimized, function(result) as.numeric(result$value), numeric(1L))
  best <- optimized[[which.min(objective_values)]]
  out <- finalize_direction(best$par)
  out$convergence <- if (!is.null(best$convergence)) best$convergence else NA_integer_
  out$optimizer_message <- if (!is.null(best$message)) best$message else ""
  out
}

make_bandwidth_grid <- function(
    score_matrix,
    multipliers = c(0.50, 0.75, 1.00, 1.50, 2.00)) {
  centered <- as.matrix(scale(score_matrix, center = TRUE, scale = FALSE))
  principal_score <- tryCatch({
    decomposition <- svd(centered, nu = 0L, nv = 1L)
    drop(centered %*% decomposition$v[, 1L, drop = FALSE])
  }, error = function(e) {
    centered[, which.max(apply(centered, 2L, stats::sd))]
  })
  reference_scale <- stats::sd(principal_score)
  if (!is.finite(reference_scale) || reference_scale <= 1e-10) {
    nonzero_sd <- apply(score_matrix, 2L, stats::sd)
    nonzero_sd <- nonzero_sd[is.finite(nonzero_sd) & nonzero_sd > 1e-10]
    reference_scale <- if (length(nonzero_sd) > 0L) max(nonzero_sd) else 1
  }
  silverman_scale <- 1.06 * reference_scale * nrow(score_matrix)^(-1 / 5)
  grid <- sort(unique(as.numeric(silverman_scale * multipliers)))
  grid[is.finite(grid) & grid > 1e-8]
}

fit_chen_score_model <- function(
    score_matrix, y,
    bandwidth_multipliers = c(0.50, 0.75, 1.00, 1.50, 2.00),
    kernel = "epanechnikov",
    denominator_cutoff = 0.10,
    n_starts = 5L,
    optimizer_maxit = 400L,
    optimizer_reltol = 1e-7,
    seed = 1L) {
  bandwidth_grid <- make_bandwidth_grid(score_matrix, multipliers = bandwidth_multipliers)
  if (length(bandwidth_grid) == 0L) {
    stop("Could not construct a positive bandwidth grid.")
  }
  candidates <- lapply(seq_along(bandwidth_grid), function(index) {
    fit_direction_fixed_bandwidth(
      score_matrix = score_matrix, y = y, bandwidth = bandwidth_grid[index],
      kernel = kernel, denominator_cutoff = denominator_cutoff,
      n_starts = n_starts, optimizer_maxit = optimizer_maxit,
      optimizer_reltol = optimizer_reltol, seed = seed + 1000L * index
    )
  })
  objectives <- vapply(candidates, function(fit) fit$objective, numeric(1L))
  selected <- which.min(objectives)
  best <- candidates[[selected]]
  best$bandwidth_grid <- bandwidth_grid
  best$selection_table <- data.frame(
    bandwidth = bandwidth_grid,
    loo_objective = objectives,
    selected = seq_along(bandwidth_grid) == selected
  )
  best$y_train <- y
  best
}

predict_chen_score_model <- function(fit, score_new, kernel = fit$kernel) {
  if (is.null(fit$eta) || is.null(fit$y_train)) {
    stop("fit must contain eta and y_train from training.")
  }
  kernel_predict_new(
    eta_train = fit$eta,
    y_train = fit$y_train,
    eta_new = fpca_index(score_new, fit$b),
    bandwidth = fit$bandwidth,
    kernel = kernel
  )
}

fit_fsir_on_basis <- function(basis_object, y_train, common_config, seed) {
  score_fit <- fit_chen_score_model(
    score_matrix = basis_object$train_scores,
    y = y_train,
    bandwidth_multipliers = common_config$bandwidth_multipliers,
    kernel = common_config$kernel,
    denominator_cutoff = common_config$denominator_cutoff,
    n_starts = common_config$n_starts,
    optimizer_maxit = common_config$optimizer_maxit,
    optimizer_reltol = common_config$optimizer_reltol,
    seed = seed
  )
  score_fit$basis_object <- basis_object
  score_fit$kernel <- common_config$kernel
  score_fit$beta_hat <- reconstruct_beta(score_fit$b, basis_object$basis)
  score_fit
}

predict_fsir_on_curves <- function(fit, X_new, tgrid, kernel = fit$kernel) {
  basis_object <- fit$basis_object
  score_new <- predict_fpca_scores(
    fpca_fit = basis_object$fit,
    X_new = X_new,
    tgrid = tgrid,
    K = basis_object$K
  )
  predict_chen_score_model(fit = fit, score_new = score_new, kernel = kernel)
}

fit_chen_fsim <- function(X_train, y_train, tgrid, config = chen_fsim_config, seed = 1L) {
  basis_object <- fit_fpca_basis(
    X_train = X_train, tgrid = tgrid,
    fve = config$fpca_fve, max_k = config$fpca_max_k
  )
  fit_fsir_on_basis(
    basis_object = basis_object,
    y_train = y_train,
    common_config = config,
    seed = seed
  )
}

align_chen_beta <- function(beta_hat, beta_ref) {
  beta_hat <- as.numeric(beta_hat)
  beta_ref <- as.numeric(beta_ref)
  scale_pos <- sum(beta_ref * beta_hat) / sum(beta_hat^2)
  scale_neg <- sum(beta_ref * (-beta_hat)) / sum(beta_hat^2)
  if (sum((scale_pos * beta_hat - beta_ref)^2) <=
        sum((scale_neg * (-beta_hat) - beta_ref)^2)) {
    as.numeric(scale_pos) * beta_hat
  } else {
    as.numeric(scale_neg) * (-beta_hat)
  }
}

# Nonparametric bootstrap of Chen-FSIR: resample (X, y) rows, full refit each time.
# Returns point fit, bootstrap beta matrix, and timing vs a single fit.
bootstrap_chen_fsim <- function(
    X_train,
    y_train,
    tgrid,
    n_boot = 200L,
    seed = 1L,
    config = chen_fsim_config,
    beta_ref = NULL,
    cores = 1L) {
  n <- nrow(X_train)
  n_boot <- as.integer(n_boot)
  cores <- max(1L, as.integer(cores))

  t_one0 <- proc.time()[["elapsed"]]
  fit0 <- fit_chen_fsim(X_train, y_train, tgrid, config = config, seed = seed)
  time_one_fit <- proc.time()[["elapsed"]] - t_one0

  if (is.null(beta_ref)) {
    beta_ref <- fit0$beta_hat
  }
  beta_ref <- as.numeric(beta_ref)
  p <- length(beta_ref)

  run_one_boot <- function(b) {
    set.seed(seed + 10000L + as.integer(b))
    idx <- sample.int(n, n, replace = TRUE)
    fit_b <- tryCatch(
      fit_chen_fsim(
        X_train = X_train[idx, , drop = FALSE],
        y_train = y_train[idx],
        tgrid = tgrid,
        config = config,
        seed = seed + as.integer(b)
      ),
      error = function(e) NULL
    )
    if (is.null(fit_b)) {
      return(rep(NA_real_, p))
    }
    align_chen_beta(fit_b$beta_hat, beta_ref)
  }

  t_boot0 <- proc.time()[["elapsed"]]
  if (cores > 1L) {
    beta_list <- parallel::mclapply(seq_len(n_boot), run_one_boot, mc.cores = cores)
  } else {
    beta_list <- lapply(seq_len(n_boot), run_one_boot)
  }
  time_n_boot <- proc.time()[["elapsed"]] - t_boot0

  beta_boot <- do.call(rbind, beta_list)
  colnames(beta_boot) <- paste0("t", seq_len(p))
  ok <- rowSums(is.finite(beta_boot)) == p

  list(
    fit = fit0,
    beta_hat = align_chen_beta(fit0$beta_hat, beta_ref),
    beta_boot = beta_boot,
    beta_ref = beta_ref,
    n_boot = n_boot,
    n_boot_success = sum(ok),
    beta_q025 = if (any(ok)) apply(beta_boot[ok, , drop = FALSE], 2L, stats::quantile, probs = 0.025, names = FALSE) else rep(NA_real_, p),
    beta_q975 = if (any(ok)) apply(beta_boot[ok, , drop = FALSE], 2L, stats::quantile, probs = 0.975, names = FALSE) else rep(NA_real_, p),
    timing = data.frame(
      time_one_fit_sec = as.numeric(time_one_fit),
      time_n_boot_sec = as.numeric(time_n_boot),
      n_boot = n_boot,
      n_boot_success = sum(ok),
      ratio_boot_over_one = as.numeric(time_n_boot) / as.numeric(time_one_fit),
      expected_linear_ratio = as.numeric(n_boot),
      stringsAsFactors = FALSE
    )
  )
}
