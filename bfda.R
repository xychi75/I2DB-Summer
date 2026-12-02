## the main setup
# K1 ~ daily PM2.5: 24-hour, one-minute curves.
# Age (years) = (clinical airDate - BIRTH) / 365.25; dates are YYYY-MM-DD.
# Select the latest clinical visit first, then exclude CDR = 0 or missing CDR.
# The two unadjusted models stay unadjusted; age enters the three adjusted models linearly.
# Both methods share training-only FPCA with FVE >= 0.9999, including within CV.
# All three mimBART versions: GP functional-weight prior, k = 1, one MCMC chain.
# Each fit uses 2,000 burn-in iterations followed by 4,000 saved draws (no thinning).
# Chen still selects its bandwidth by 10-fold CV; the fixed BART settings are
# evaluated on the same ten folds. Test outcomes are used only for final evaluation.
research_dir <- path.expand("~/Library/CloudStorage/Dropbox/Research/I2DB Summer")
repo_root <- file.path(research_dir, "MIM-BART-main")
data_dir <- file.path(research_dir, "air_pollution")

private_library <- "/Users/rxchi/Documents/Codex/2026-09-29/say-now-i-would-like-to/work/Rlib"
.libPaths(c(private_library, .libPaths()))
library(mimBart)
library(fdapace)
stopifnot(requireNamespace("posterior", quietly = TRUE))
if (!"gfsim_bart_mixed" %in% getNamespaceExports("mimBart"))
  stop("Restart R and load the private mimBart extension for the inside-f model.")
chen_script <- file.path(repo_root, "fsim_runs", "chen_fsim.R")
source(chen_script)
stopifnot(is.function(fit_chen_score_model), is.function(predict_chen_score_model))
seed <- 929L
set.seed(seed)

# 24h files: day_mean_by_minute.rds, day_mean_by_5min.rds,
#            day_mean_by_10min.rds, day_mean_by_hour.rds
# 7day files: minute_mean.rds, five_min_mean.rds, ten_min_mean.rds, hourly_mean.rds
curve_file <- "day_mean_by_hour.rds"
curve_data <- readRDS(file.path(data_dir, curve_file))
complete_clinical <- readRDS(file.path(research_dir, "complete_clinical.rds"))
curve_type <- "24h"
step_minutes <- 60     # 1, 5, 10, or 60; must match the chosen object
pollutant_column <- "PM2.5" # replace with the exact PM2.5 column name/case if different
if (!pollutant_column %in% names(curve_data))
  stop("Set pollutant_column to the exact PM2.5 column name in the selected curve dataset.")

clinical_id_col <- "ID"
curve_id_col <- "id"
outcome_column <- "K1"
education_column <- "EDUC"
birth_date_column <- "BIRTH"
birth_date_format <- "%Y-%m-%d"
cdr_column <- "cdr"
air_clin_diff_column <- "air_clin_diff"
sex_column <- "sex"
apoe_column <- "apoe" 
race_column <- "race"
day_column <- "day" 
hour_column <- "hour"
minute_column <- NULL
clinical_date_column <- "airDate"
recording_date_column <- "airDate"
clinical_date_format <- "%Y-%m-%d"
recording_date_format <- "%Y-%m-%d"
recording_id_column <- NULL
recording_date_type <- "session_start"
# session_start: the SAME start/reference date on every row in a recording session.
# calendar_day: actual calendar date on each row. For 7day data, subtract day - 1
# to derive the session start. For 24h data, each calendar day is one recording.
max_gap_days <- Inf # optionally restrict the allowed absolute date gap

sex_map <- c("f" = 0, "m" = 1)
race_map <- c("white" = 0, "black" = 1)

fve_target <- 0.9999
max_components <- Inf # no 20-component cap: retain enough components to reach the target

# Separate outputs and a new participant split for this age/CDR-restricted analysis.
# Dataset, pollutant, outcome and FVE are included to distinguish runs.
run_label <- paste(tools::file_path_sans_ext(basename(curve_file)), curve_type,
                   paste0(step_minutes, "min"), outcome_column, pollutant_column,
                   "age_CDRnonzero", paste0("FVE", format(fve_target, scientific = FALSE)), sep = "_")
run_label <- gsub("[^A-Za-z0-9_.-]+", "_", run_label)
out_dir <- file.path(research_dir, paste0("date_matched_10fold_GP_single_chain_results_", run_label))
split_file <- file.path(out_dir, "participant_split.csv")
num_burn <- 2000L
num_save <- 4000L
num_trees <- 20L
n_boot <- 2000L
n_folds <- 10L
cv_workers <- 2L # 1 = sequential; start with 2, then try 3 if sufficient memory
chen_starts <- 5L
chen_maxit <- 400L
bart_grid <- data.frame(k = 1, lengthscale = 0.2, variance = 1)
chen_grid <- data.frame(bandwidth_multiplier = c(.5, 1, 2))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output directory: ", out_dir)

# Called once at the very end, after all results and plots have been saved.
completion_ting <- function() {
  player <- "/usr/bin/afplay"
  sound <- "/System/Library/Sounds/Glass.aiff"
  if (identical(Sys.info()[["sysname"]], "Darwin") &&
      file.exists(player) && file.exists(sound)) {
    status <- tryCatch(
      suppressWarnings(system2(player, args = shQuote(sound),
                               stdout = FALSE, stderr = FALSE, wait = TRUE)),
      error = function(e) 1L
    )
    if (isTRUE(status == 0L)) return(invisible(NULL))
  }
  cat("\a") # terminal bell fallback if macOS audio is unavailable
  invisible(NULL)
}

## FPCA
rmse <- function(y, prediction) sqrt(mean((y - prediction)^2))
number <- function(x) {
  z <- suppressWarnings(as.numeric(as.character(x))) # safe for numeric-looking factors
  if (any(!is.na(x) & !is.finite(z))) stop("Check a numeric column: non-numeric/infinite values found.")
  z
}

code_apoe4 <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "na", "n/a", "nan")] <- NA_character_
  ifelse(is.na(x), NA_integer_, as.integer(grepl("4", x, fixed = TRUE)))
}

read_date <- function(x, format, label) {
  if (inherits(x, "Date")) return(x)
  value <- trimws(as.character(x))
  value[value == ""] <- NA_character_
  result <- as.Date(value, format = format)
  if (any(!is.na(value) & is.na(result)))
    stop("Check the date format for ", label, ". Numeric date codes need an explicit origin.")
  result
}

nearest_recording <- function(records, clinical, id_col, date_col, session_col = NULL,
                              date_format = "%Y-%m-%d", max_gap = Inf) {
  required <- c(id_col, date_col, session_col)
  stopifnot(all(required %in% names(records)), !anyDuplicated(clinical$id),
            length(max_gap) == 1L, !is.na(max_gap), max_gap >= 0)
  id <- trimws(as.character(records[[id_col]]))
  date <- read_date(records[[date_col]], date_format, date_col)
  session <- if (is.null(session_col)) as.character(date) else
    trimws(as.character(records[[session_col]]))
  valid <- !is.na(id) & nzchar(id) & !is.na(date) & !is.na(session) & nzchar(session)
  if (any(!valid)) warning(sum(!valid), " recording rows lack an ID, session or date and are excluded.")
  rows <- which(valid & id %in% clinical$id)
  candidates <- unique(data.frame(id = id[rows], session = session[rows],
                                  recording_date = date[rows]))
  if (anyDuplicated(candidates[c("id", "session")]))
    stop("A session has multiple reference dates. Supply a common start/reference date per session.")
  candidates$clinical_date <- clinical$clinical_date[match(candidates$id, clinical$id)]
  candidates$signed_gap_days <- as.numeric(candidates$recording_date - candidates$clinical_date)
  candidates$gap_days <- abs(candidates$signed_gap_days)
  candidates <- candidates[candidates$gap_days <= max_gap, ]
  # Ties: choose the earlier recording date, then the session ID in sorted order.
  candidates <- candidates[order(candidates$id, candidates$gap_days,
                                  candidates$recording_date, candidates$session), ]
  matches <- candidates[!duplicated(candidates$id), , drop = FALSE]
  selected <- match(id, matches$id)
  keep <- valid & !is.na(selected) & session == matches$session[selected]
  keep[is.na(keep)] <- FALSE
  list(records = records[keep, , drop = FALSE], matches = matches)
}


raw <- as.data.frame(complete_clinical)
stopifnot(all(c(clinical_id_col, clinical_date_column, outcome_column,
                education_column, birth_date_column, cdr_column, air_clin_diff_column,
                sex_column, apoe_column, race_column) %in% names(raw)))
raw$.id <- trimws(as.character(raw[[clinical_id_col]]))
raw$.clinical_date <- read_date(raw[[clinical_date_column]], clinical_date_format, clinical_date_column)
valid_date <- !is.na(raw$.id) & nzchar(raw$.id) & !is.na(raw$.clinical_date)
if (any(!valid_date)) warning(sum(!valid_date), " clinical rows lack a participant ID or visit date.")
raw <- raw[valid_date, , drop = FALSE]
raw <- raw[order(raw$.id, raw$.clinical_date, decreasing = TRUE), , drop = FALSE]
latest <- raw[!duplicated(raw$.id), c(".id", ".clinical_date"), drop = FALSE]
raw <- raw[raw$.clinical_date == latest$.clinical_date[match(raw$.id, latest$.id)], , drop = FALSE]
raw <- unique(raw[c(".id", ".clinical_date", outcome_column, education_column,
                    birth_date_column, cdr_column, air_clin_diff_column,
                    sex_column, apoe_column, race_column)])
if (anyDuplicated(raw$.id)) stop("Conflicting records share a participant's latest clinical date; resolve these ties first.")
# Decimal age at clinical airDate, not age today. Missing birth dates yield NA age.
birth_date <- read_date(raw[[birth_date_column]], birth_date_format, birth_date_column)
if (any(birth_date > raw$.clinical_date, na.rm = TRUE))
  stop("BIRTH occurs after clinical airDate. Check those dates before calculating age.")
age <- as.numeric(raw$.clinical_date - birth_date) / 365.25
cdr <- number(raw[[cdr_column]])
sex <- tolower(trimws(as.character(raw[[sex_column]])))
race <- tolower(trimws(as.character(raw[[race_column]])))
stopifnot(all(na.omit(sex) %in% names(sex_map)), all(c(sex_map, race_map) %in% 0:1))
d <- data.frame(id = raw$.id, clinical_date = raw$.clinical_date,
                Y = number(raw[[outcome_column]]), age = age,
                education = number(raw[[education_column]]),
                air_clin_diff = number(raw[[air_clin_diff_column]]),
                sex = unname(sex_map[sex]), APOE4 = code_apoe4(raw[[apoe_column]]),
                race = unname(race_map[race]))
stopifnot(!anyNA(d$id), all(nzchar(d$id)), !anyDuplicated(d$id))
cdr_eligible <- !is.na(cdr) & cdr == 0
complete_clinical_row <- complete.cases(d)
keep <- cdr_eligible & race %in% names(race_map) & complete_clinical_row
write.csv(data.frame(id = d$id, clinical_date = d$clinical_date, age = d$age,
                     cdr = cdr, cdr_eligible = cdr_eligible,
                     complete_clinical_row = complete_clinical_row, clinical_eligible = keep),
          file.path(out_dir, "clinical_eligibility.csv"), row.names = FALSE)
d <- d[keep, , drop = FALSE]
stopifnot(length(unique(d$Y)) > 2L)

raw <- as.data.frame(curve_data)
stopifnot(recording_date_column %in% names(raw),
          recording_date_type %in% c("session_start", "calendar_day"))
raw$.recording_date <- read_date(raw[[recording_date_column]], recording_date_format, recording_date_column)
if (curve_type == "7day" && recording_date_type == "calendar_day") {
  stopifnot(day_column %in% names(raw))
  day <- number(sub("^day[[:space:]]*", "", tolower(trimws(as.character(raw[[day_column]])))))
  stopifnot(all(na.omit(day) %in% 1:7))
  raw$.recording_date <- raw$.recording_date - (day - 1)
}
matched <- nearest_recording(raw, d, curve_id_col, ".recording_date",
                              recording_id_column, max_gap = max_gap_days)
write.csv(matched$matches, file.path(out_dir, "nearest_recording_matches.csv"), row.names = FALSE)
raw <- matched$records
if (!nrow(raw)) stop("No recordings could be matched. Check participant IDs and date columns.")

if (is.null(minute_column)) {
  minute_column <- ".minute"
  raw[[minute_column]] <- 0L
}
stopifnot(all(c(curve_id_col, hour_column, minute_column, pollutant_column) %in% names(raw)))
aq <- data.frame(id = trimws(as.character(raw[[curve_id_col]])),
                 hour = number(raw[[hour_column]]), minute = number(raw[[minute_column]]),
                 value = number(raw[[pollutant_column]]))
stopifnot(!anyNA(aq[, c("id", "hour", "minute")]), all(nzchar(aq$id)),
          all(aq$hour %in% 0:23), all(aq$minute >= 0 & aq$minute < 60))
stopifnot(curve_type %in% c("24h", "7day"), step_minutes %in% c(1, 5, 10, 60))
duration <- if (curve_type == "24h") 1440 else 7 * 1440
aq$time <- 60 * aq$hour + aq$minute
if (curve_type == "7day") {
  stopifnot(day_column %in% names(raw))
  day <- number(sub("^day[[:space:]]*", "", tolower(trimws(as.character(raw[[day_column]])))))
  stopifnot(!anyNA(day), all(day %in% 1:7))
  aq$time <- (day - 1) * 1440 + aq$time
  if (anyDuplicated(aq[, c("id", "time")])) stop("Duplicate participant/day/hour/minute records.")
} else {
  aq <- aggregate(aq$value, list(id = aq$id, time = aq$time),
                  function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
  names(aq)[3] <- "value"
}
grid_minutes <- seq(0, duration - step_minutes, by = step_minutes)
stopifnot(all(aq$time %in% grid_minutes))
aq <- aq[aq$id %in% d$id, ]
X <- matrix(NA_real_, nrow(d), length(grid_minutes), dimnames = list(d$id, NULL))
X[cbind(match(aq$id, d$id), match(aq$time, grid_minutes))] <- aq$value
complete_curve <- rowSums(is.na(X)) == 0L
write.csv(data.frame(id = d$id, complete_curve = complete_curve),
          file.path(out_dir, "curve_eligibility.csv"), row.names = FALSE)
d <- d[complete_curve, ]; X <- X[complete_curve, , drop = FALSE]
time <- grid_minutes / duration
# All five specifications use the same eligible participants, including complete age.
# Age is linear in both adjusted models and in the mimBART inside-f specification.
C <- model.matrix(~ age + education + air_clin_diff + sex + APOE4 + race, d)[, -1, drop = FALSE]
inside_f <- c("APOE4", "sex", "race")
linear_only <- setdiff(colnames(C), inside_f) # age, education and air_clin_diff
stopifnot(all(is.finite(X)), all(is.finite(C)))
if (floor(.9 * nrow(d)) < n_folds || nrow(d) - floor(.9 * nrow(d)) < 2L)
  stop("Too few eligible participants for ten nonempty training folds and a test set. See the eligibility CSV files.")
# Split by participant ID: 90% training, 10% testing; ten folds inside training.
if (file.exists(split_file)) {
  split <- read.csv(split_file, colClasses = c(id = "character"))
  if (anyDuplicated(split$id) || !setequal(split$id, d$id))
    stop("The saved split has a different cohort. Choose a common cohort before comparing settings.")
  split <- split[match(d$id, split$id), ]
} else {
  set.seed(seed)
  train <- sort(sample(seq_len(nrow(d)), floor(.9 * nrow(d))))
  split <- data.frame(id = d$id, group = "test", fold = NA_integer_)
  split$group[train] <- "train"
  split$fold[train] <- sample(rep(seq_len(n_folds), length.out = length(train)))
  write.csv(split, split_file, row.names = FALSE)
}
train <- which(split$group == "train"); test <- which(split$group == "test")
stopifnot(all(split$group %in% c("train", "test")), num_burn >= 0L, num_save >= 4L, n_boot >= 2L,
          length(train) == floor(.9 * nrow(d)), length(test) >= 2L,
          setequal(split$fold[train], seq_len(n_folds)), all(is.na(split$fold[test])))
write.csv(split, file.path(out_dir, "participant_split.csv"), row.names = FALSE)
saveRDS(list(clinical_train = d[train, ], clinical_test = d[test, ],
             X_train = X[train, ], X_test = X[test, ], time_minutes = grid_minutes),
        file.path(out_dir, "train_test_data.rds"))

# Learn a basis from training curves only, then project new curves using that basis.
# For complete curves, trapezoid-weighted SVD implements functional L2 PCA on
# the native time grid. This is the same approach used for minute curves in the
# original script; use it at every resolution so all available components can be
# retained when needed for 99.99% FVE. No downsampling or score standardization.
# It does not impute missing readings or model measurement error.
fpca_split <- function(A, B) {
  stopifnot(is.matrix(A), is.matrix(B), nrow(A) >= 2L, ncol(A) >= 2L,
            ncol(A) == ncol(B), ncol(A) == length(time),
            all(is.finite(A)), all(is.finite(B)), all(is.finite(time)),
            all(diff(time) > 0), length(fve_target) == 1L,
            is.finite(fve_target), fve_target > 0, fve_target < 1,
            length(max_components) == 1L, !is.na(max_components), max_components >= 1)
  dt <- diff(time)
  w <- c(dt[1]/2, (head(dt, -1) + tail(dt, -1))/2, tail(dt, 1)/2)
  mean_curve <- colMeans(A)
  centered <- sweep(A, 2, mean_curve)
  total_ss <- sum(centered^2 %*% w)
  if (total_ss <= 1e-12) stop("The training curves have no variation.")
  limit <- min(max_components, nrow(A) - 1L, ncol(A))
  sv <- svd(sweep(centered, 2, sqrt(w), "*"), nu = 0, nv = limit)
  fractions <- cumsum(sv$d^2) / sum(sv$d^2)
  K <- which(fractions >= fve_target)[1L]
  if (is.na(K) || K > limit)
    stop("The component cap prevents reaching the FVE target. Use max_components = Inf.")
  phi <- sweep(sv$v[, seq_len(K), drop = FALSE], 1, sqrt(w), "/")
  Z <- centered %*% sweep(phi, 1, w, "*")
  Znew <- sweep(B, 2, mean_curve) %*% sweep(phi, 1, w, "*")
  Ahat <- sweep(Z %*% t(phi), 2, mean_curve, "+")
  Bhat <- sweep(Znew %*% t(phi), 2, mean_curve, "+")
  achieved_fve <- 1 - sum((A - Ahat)^2 %*% w) / total_ss
  if (achieved_fve < fve_target - 1e-8)
    stop("The FPCA reconstruction did not reach the requested training FVE.")
  # Fixed grid ONLY for the functional-weight GP prior; scores keep native resolution.
  prior_time <- seq(min(time), max(time), length.out = 201)
  prior_basis <- sapply(seq_len(K), function(k) approx(time, phi[, k], prior_time)$y)
  list(Z = Z, Znew = Znew, phi = phi, mean = mean_curve, K = K,
       prior_time = prior_time, prior_basis = matrix(prior_basis, 201, K),
       train_reconstruction = Ahat, new_reconstruction = Bhat, achieved_fve = achieved_fve)
}

# Fit FPCA on the 90% training data and inspect reconstruction.
fp <- fpca_split(X[train, , drop = FALSE], X[test, , drop = FALSE])
message(sprintf("Training FPCA: K = %d; target FVE = %.4f; achieved FVE = %.8f",
                fp$K, fve_target, fp$achieved_fve))
write.csv(data.frame(target_fve = fve_target, achieved_fve = fp$achieved_fve,
                     K = fp$K, n_train = length(train), n_test = length(test)),
          file.path(out_dir, "fpca_summary.csv"), row.names = FALSE)
saveRDS(list(fpca = fp, train_ids = d$id[train], test_ids = d$id[test], time = time),
        file.path(out_dir, "fpca.rds"))
write.csv(data.frame(id = d$id[train], fp$Z), file.path(out_dir, "scores_train.csv"), row.names = FALSE)
write.csv(data.frame(id = d$id[test], fp$Znew), file.path(out_dir, "scores_test.csv"), row.names = FALSE)
write.csv(data.frame(time_minutes = grid_minutes, mean = fp$mean, fp$phi),
          file.path(out_dir, "fpca_basis.csv"), row.names = FALSE)
reconstructed <- X
reconstructed[train, ] <- fp$train_reconstruction
reconstructed[test, ] <- fp$new_reconstruction
write.csv(data.frame(id = d$id, group = split$group, rmse = sqrt(rowMeans((X - reconstructed)^2))),
          file.path(out_dir, "reconstruction_rmse.csv"), row.names = FALSE)
# Reconstruct each original pollutant curve, not the scalar index eta:
# X_hat_i(t) = training_mean(t) + sum_k score_ik * eigenfunction_k(t).
# Both groups use the SAME basis and mean learned from the 90% training set.
# Pick the first three people in each group without selecting by reconstruction quality.
reconstruction_examples <- c(head(train, 3), head(test, 3))
plot_fpca_reconstruction <- function() {
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(mfrow = c(2, 3), mar = c(4, 4, 3.5, 1), oma = c(3, 0, 2.5, 0))
  plot_time <- if (curve_type == "24h") grid_minutes / 60 else grid_minutes / 1440
  time_label <- if (curve_type == "24h") "Time (hours)" else "Time since start (days)"
  for (i in reconstruction_examples) {
    plot(plot_time, X[i, ], type = "l", col = "grey45", lwd = 1.5,
         xlab = time_label, ylab = pollutant_column,
         main = paste(if (i %in% train) "Training:" else "Test:", d$id[i]),
         cex.main = .9, ylim = range(X[i, ], reconstructed[i, ]))
    lines(plot_time, reconstructed[i, ], col = "#246A96", lwd = 2, lty = 2)
    mtext(sprintf("Reconstruction RMSE = %.3g", rmse(X[i, ], reconstructed[i, ])),
          side = 3, line = .3, cex = .8)
  }
  mtext(sprintf("FPCA reconstruction: %d components; %.4f%% of training variation retained",
                fp$K, 100 * fp$achieved_fve), side = 3, outer = TRUE, line = .7, cex = 1)
  # One shared legend below the six panels, outside the curve areas.
  par(fig = c(0, 1, 0, .07), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("center", legend = c("Observed curve", "FPCA reconstruction"),
         col = c("grey45", "#246A96"), lty = c(1, 2), lwd = c(1.5, 2),
         horiz = TRUE, bty = "n", cex = 1)
}
pdf(file.path(out_dir, "reconstruction.pdf"), width = 12, height = 7)
plot_fpca_reconstruction()
dev.off()
png(file.path(out_dir, "reconstruction.png"), width = 1920, height = 1120, res = 160)
plot_fpca_reconstruction()
dev.off()
# Reconstruction RMSE measures curve approximation in pollutant units, not Y prediction.
# FPC scores are NOT the final index: eta = Z %*% gamma is learned by each model.


## mimBART vs Chen-FSIR
# Chen with joint linear adjustment: an extension of the supplied code.
# For each direction, smooth BOTH Y and C using the same leave-one-out smoother.
# Regress (I-S)Y on (I-S)C, then optimize the profiled objective over the direction.
# This is not the two-stage procedure Y ~ C followed by fitting fixed residuals.
chen_linear <- function(Z, y, C, multiplier, fit_seed) {
  Cs <- scale(C); h <- make_bandwidth_grid(Z, multiplier)
  if (length(h) != 1L) stop("Expected one positive Chen bandwidth per candidate.")
  profile <- function(b, return_fit = FALSE) {
    b <- normalize_direction(b)
    if (is.null(b)) return(if (return_fit) NULL else 1e12)
    eta <- drop(Z %*% b)
    W <- kernel_values(outer(eta, eta, "-") / h, "epanechnikov"); diag(W) <- 0
    denominator <- rowSums(W); ok <- denominator >= .1
    if (sum(ok) < max(5L, ncol(C) + 2L, ceiling(length(y)/2)))
      return(if (return_fit) NULL else 1e12)
    S <- W[ok, , drop = FALSE] / denominator[ok]
    fit <- lm.fit(Cs[ok, , drop = FALSE] - S %*% Cs, y[ok] - drop(S %*% y))
    if (fit$rank < ncol(C)) return(if (return_fit) NULL else 1e12)
    loss <- mean(fit$residuals^2) + (1 - mean(ok)) * var(y)
    if (!return_fit) return(loss)
    list(b = orient_direction(b), beta = fit$coefficients / attr(Cs, "scaled:scale"))
  }
  starts <- make_initial_directions(Z, y, h, "epanechnikov", .1, chen_starts, fit_seed)
  if (ncol(Z) == 1L) best <- list(par = 1, convergence = 0L)
  else {
    fits <- lapply(starts, function(b) optim(b, profile, method = "Nelder-Mead",
                                            control = list(maxit = chen_maxit)))
    best <- fits[[which.min(sapply(fits, function(f) f$value))]]
  }
  fit <- profile(best$par, return_fit = TRUE)
  if (is.null(fit)) stop("Joint Chen fit failed: insufficient kernel support or singular covariates.")
  fit$eta <- drop(Z %*% fit$b); fit$y_train <- y - drop(C %*% fit$beta)
  fit$bandwidth <- h; fit$kernel <- "epanechnikov"; fit$convergence <- best$convergence
  fit
}

fit_method <- function(method, adjustment, fp, y, Ctrain, Cnew, tuning, fit_seed) {
  set.seed(fit_seed)
  if (sd(y) <= 1e-10) stop("Training Y is constant.")
  linear_covariates <- if (adjustment == "inside_f") Ctrain[, linear_only, drop = FALSE] else Ctrain
  if (adjustment != "unadjusted" &&
      qr(cbind(1, linear_covariates))$rank < ncol(linear_covariates) + 1L)
    stop("A training fold has constant/redundant linear covariates. Review the covariate specification.")
  if (method == "Chen" && adjustment == "unadjusted") {
    fit <- fit_chen_score_model(fp$Z, y, bandwidth_multipliers = tuning$bandwidth_multiplier,
                               n_starts = chen_starts, optimizer_maxit = chen_maxit, seed = fit_seed)
    fit$kernel <- "epanechnikov"
    prediction <- predict_chen_score_model(fit, fp$Znew, kernel = "epanechnikov")
  } else if (method == "Chen" && adjustment == "linear") {
    fit <- chen_linear(fp$Z, y, Ctrain, tuning$bandwidth_multiplier, fit_seed)
    prediction <- predict_chen_score_model(fit, fp$Znew, kernel = "epanechnikov") + drop(Cnew %*% fit$beta)
  } else {
    hypers <- FsimHypers(y = y, basis = fp$prior_basis, time_grid = fp$prior_time,
                         n_test = nrow(fp$Znew), num_tree = num_trees, k = tuning$k,
                         z_normalize = "ecdf_train") # no pooled train/test ranks
    args <- list(Z = fp$Z, Y = y, Z_test = fp$Znew, hypers = hypers,
                 opts = Opts(num_burn = num_burn, num_save = num_save, num_thin = 1L),
                 gamma_prior = list(type = "gp", lengthscale = tuning$lengthscale, variance = tuning$variance),
                 gamma_init = rnorm(fp$K), gamma_prop_sd = 0.10, verbose = FALSE)
    if (adjustment == "unadjusted") fit <- do.call(fsim_bart, args)
    if (adjustment == "linear")
      fit <- do.call(gfsim_bart_regression, c(args, list(V_l = Ctrain, V_l_test = Cnew)))
    if (adjustment == "inside_f")
      fit <- do.call(gfsim_bart_mixed, c(args, list(
        V_l = Ctrain[, linear_only, drop = FALSE], V_l_test = Cnew[, linear_only, drop = FALSE],
        V_nl = Ctrain[, inside_f, drop = FALSE], V_nl_test = Cnew[, inside_f, drop = FALSE])))
    prediction <- fit$y_hat_test_mean # already back on the original Y scale
  }
  stopifnot(length(prediction) == nrow(fp$Znew), all(is.finite(prediction)))
  list(prediction = prediction, fit = fit)
}

# Two METHODS; the entries below are their covariate-adjustment specifications.
# inside_f means APOE4/sex/race inside f, with age, education and air_clin_diff linear.
# Mathematical specifications (each model learns its own index direction gamma):
# eta_i = sum_k Z_ik * gamma_k; E = education, S = sex, A = APOE4, R = race.
# G = age at clinical airDate; D = supplied air_clin_diff. Both enter adjusted versions linearly.
# Chen unadjusted: Y_i = g(eta_i) + error_i.
# Chen linear:    Y_i = g(eta_i) + b_G*G_i + b_E*E_i + b_D*D_i + b_S*S_i + b_A*A_i + b_R*R_i + error_i.
# BART unadjusted: Y_i = f(eta_i) + error_i.
# BART linear:    Y_i = f(eta_i) + b_G*G_i + b_E*E_i + b_D*D_i + b_S*S_i + b_A*A_i + b_R*R_i + error_i.
# BART inside_f:  Y_i = f(eta_i, A_i, S_i, R_i) + b_G*G_i + b_E*E_i + b_D*D_i + error_i.
# Here g is fitted by the supplied Chen kernel method; f is a sum of BART trees.
# Coefficients and response functions are fitted separately for each specification.
# It does NOT mean a mixed-effects model. Every specification has one functional index.
methods <- c("Chen", "mimBART")
adjustments <- list(Chen = c("unadjusted", "linear"),
                    mimBART = c("unadjusted", "linear", "inside_f"))

# Fit one CV fold: learn FPCA on nine folds and predict the remaining fold.
# A candidate is one hyperparameter setting, not an additional model version.
# Even a one-row tuning grid is evaluated in all ten folds.
fit_cv_fold <- function(task) {
  f <- task$fold; a <- task$a; b <- task$b
  began <- proc.time()[["elapsed"]]
  message("CV fold ", f, " starting (", length(a), " training participants)")
  set.seed(task$run_seed + f)
  fold_fp <- fpca_split(X[a, , drop = FALSE], X[b, , drop = FALSE])
  grids <- list(Chen = chen_grid, mimBART = bart_grid)
  scores <- predictions <- list()
  for (method in methods) for (adjustment in adjustments[[method]]) {
    grid <- grids[[method]]
    for (g in seq_len(nrow(grid))) {
      started <- proc.time()[["elapsed"]]
      fit <- fit_method(method, adjustment, fold_fp, d$Y[a],
        C[a, , drop = FALSE], C[b, , drop = FALSE], grid[g, , drop = FALSE],
        task$run_seed + 100L*g + f)
      scores[[length(scores) + 1L]] <- data.frame(method = method, adjustment = adjustment,
        candidate = g, fold = f, K = fold_fp$K,
        target_fve = fve_target, achieved_fve = fold_fp$achieved_fve, n = length(b),
        rmse = rmse(d$Y[b], fit$prediction), seconds = proc.time()[["elapsed"]] - started)
      predictions[[length(predictions) + 1L]] <- data.frame(method = method,
        adjustment = adjustment, candidate = g, fold = f, id = d$id[b],
        observed = d$Y[b], predicted = fit$prediction)
    }
  }
  message("CV fold ", f, " finished in ", round(proc.time()[["elapsed"]] - began, 1), " seconds")
  list(scores = do.call(rbind, scores), predictions = do.call(rbind, predictions))
}

start_cv_cluster <- function(workers = cv_workers) {
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L,
            workers == as.integer(workers))
  if (workers == 1L) return(NULL)
  cl <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla",
                                   outfile = file.path(out_dir, "cv_worker_progress.log"))
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(paths, chen_path, rng_kind) {
    .libPaths(paths)
    suppressPackageStartupMessages(library(mimBart))
    suppressPackageStartupMessages(library(fdapace))
    source(chen_path, local = .GlobalEnv)
    do.call(RNGkind, as.list(rng_kind))
    if (!"gfsim_bart_mixed" %in% getNamespaceExports("mimBart"))
      stop("The worker loaded an unextended mimBart package.")
    NULL
  }, .libPaths(), normalizePath(chen_script, mustWork = TRUE), RNGkind())
  parallel::clusterExport(cl, c(
    "X", "C", "d", "time", "max_components", "fve_target", "num_burn", "num_save",
    "num_trees", "chen_starts", "chen_maxit", "bart_grid", "chen_grid", "methods",
    "adjustments", "inside_f", "linear_only", "rmse", "fpca_split", "chen_linear",
    "fit_method", "fit_cv_fold"), envir = environment(fit_method))
  ready <- TRUE
  cl
}

# Run the SAME ten participant folds for every version and tuning candidate.
# FPCA and model fitting use only the nine training folds for each prediction.
# Select Chen bandwidth by pooled CV RMSE and evaluate the fixed BART setting.
# The 10% test set never enters this function.
run_cv <- function(indices, folds, run_seed) {
  stopifnot(length(indices) == length(folds), !anyDuplicated(indices),
            !anyNA(folds), setequal(folds, seq_len(n_folds)))
  grids <- list(Chen = chen_grid, mimBART = bart_grid)
  stopifnot(all(vapply(grids, nrow, integer(1)) >= 1L))
  tasks <- lapply(seq_len(n_folds), function(f) list(
    fold = f, a = indices[folds != f], b = indices[folds == f], run_seed = run_seed))
  per_fold <- sum(vapply(methods, function(m)
    nrow(grids[[m]]) * length(adjustments[[m]]), integer(1)))
  message("10-fold CV: ", length(tasks), " folds x ", per_fold,
          " fits; workers = ", if (is.null(cv_cluster)) 1L else length(cv_cluster))
  if (!is.null(cv_cluster)) message("Progress log: ", file.path(out_dir, "cv_worker_progress.log"))
  answers <- if (is.null(cv_cluster)) lapply(tasks, fit_cv_fold) else
    parallel::parLapplyLB(cv_cluster, tasks, fit_cv_fold, chunk.size = 1L)
  scores <- do.call(rbind, lapply(answers, function(x) x$scores))
  predictions <- do.call(rbind, lapply(answers, function(x) x$predictions))

  chosen <- list()
  for (method in methods) for (adjustment in adjustments[[method]]) {
    label <- paste(method, adjustment, sep = "_")
    grid <- grids[[method]]
    pooled <- sapply(seq_len(nrow(grid)), function(g) {
      rows <- scores[scores$method == method & scores$adjustment == adjustment & scores$candidate == g, ]
      stopifnot(nrow(rows) == n_folds, all(is.finite(rows$rmse)))
      sqrt(weighted.mean(rows$rmse^2, rows$n))
    })
    chosen[[label]] <- which.min(pooled)
    write.csv(cbind(candidate = seq_len(nrow(grid)), grid, tuning_rmse = pooled,
                    selected = seq_len(nrow(grid)) == chosen[[label]]),
              file.path(out_dir, paste0(label, "_tuning.csv")), row.names = FALSE)
  }
  # Retain the ten fold errors/predictions for each version's selected setting.
  # Chen uses CV for tuning; BART has one prespecified setting. Both share the same folds.
  scores$selected <- scores$candidate == unname(unlist(chosen)[paste(scores$method, scores$adjustment, sep = "_")])
  selected_prediction <- predictions$candidate ==
    unname(unlist(chosen)[paste(predictions$method, predictions$adjustment, sep = "_")])
  cv <- scores[scores$selected, , drop = FALSE]
  cv_predictions <- predictions[selected_prediction, , drop = FALSE]
  for (method in methods) for (adjustment in adjustments[[method]]) {
    rows <- cv_predictions[cv_predictions$method == method & cv_predictions$adjustment == adjustment, ]
    stopifnot(nrow(rows) == length(indices), !anyDuplicated(rows$id),
              setequal(rows$id, d$id[indices]))
  }
  write.csv(scores, file.path(out_dir, "cv_all_candidates.csv"), row.names = FALSE)
  write.csv(cv, file.path(out_dir, "cv_folds.csv"), row.names = FALSE)
  write.csv(cv_predictions, file.path(out_dir, "cv_predictions.csv"), row.names = FALSE)
  list(selected = chosen, folds = cv, predictions = cv_predictions)
}

cv_cluster <- start_cv_cluster()
cv_result <- tryCatch(
  run_cv(train, split$fold[train], seed + 500000L),
  finally = {
    if (!is.null(cv_cluster)) parallel::stopCluster(cv_cluster)
    cv_cluster <- NULL
  }
)
selected <- cv_result$selected
cv <- cv_result$folds
cv_predictions <- cv_result$predictions

## Results and visualization
# Refit on all 90%: CV-selected Chen bandwidth and fixed GP BART settings.
# Each BART fit has ONE chain with num_burn warm-up and num_save retained draws.
# Test RMSE uses observed Y, not a residualized outcome or a simulated signal.
# CV SD is across folds. Test bootstrap SD resamples people, with the fitted model fixed.
set.seed(seed + 5000L)
bootstrap_ids <- replicate(n_boot, sample(seq_along(test), replace = TRUE))
results <- data.frame()
for (method in methods) for (adjustment in adjustments[[method]]) {
  label <- paste(method, adjustment, sep = "_")
  grid <- if (method == "Chen") chen_grid else bart_grid
  tuning <- grid[selected[[label]], , drop = FALSE]
  is_bart <- method == "mimBART"
  message("Final training fit: ", method, " / ", adjustment)
  fits <- list(fit_method(method, adjustment, fp, d$Y[train],
                         C[train, , drop = FALSE], C[test, , drop = FALSE],
                         tuning, seed + 10001L))
  prediction <- fits[[1]]$prediction
  boot <- apply(bootstrap_ids, 2, function(i) rmse(d$Y[test][i], prediction[i]))
  rows <- cv[cv$method == method & cv$adjustment == adjustment, ]
  results <- rbind(results, data.frame(method = method, adjustment = adjustment,
    K = fp$K, target_fve = fve_target, achieved_fve = fp$achieved_fve,
    tuning_cv_rmse_mean = mean(rows$rmse), tuning_cv_rmse_sd = sd(rows$rmse),
    tuning_cv_rmse_pooled = sqrt(weighted.mean(rows$rmse^2, rows$n)),
    test_rmse = rmse(d$Y[test], prediction),
    test_bootstrap_mean = mean(boot), test_bootstrap_sd = sd(boot)))
  write.csv(data.frame(id = d$id[test], Y = d$Y[test], prediction = prediction),
            file.path(out_dir, paste0(label, "_predictions.csv")), row.names = FALSE)
  saveRDS(fits, file.path(out_dir, paste0(label, "_fits.rds")))
  if (is_bart) {
    draws <- cbind(sigma = fits[[1]]$fit$sigma, fits[[1]]$fit$fsim_gamma)
    colnames(draws) <- c("sigma", paste0("gamma", seq_len(fp$K)))
    stopifnot(nrow(draws) == num_save)
    diagnostic <- posterior::summarise_draws(
      posterior::as_draws_matrix(draws), "mean", "sd", "ess_bulk", "ess_tail", "mcse_mean")
    write.csv(diagnostic, file.path(out_dir, paste0(label, "_mcmc.csv")), row.names = FALSE)
    if (any(!is.finite(diagnostic$ess_bulk)) || any(!is.finite(diagnostic$ess_tail)) ||
        any(diagnostic$ess_bulk < 400, na.rm = TRUE) || any(diagnostic$ess_tail < 400, na.rm = TRUE))
      warning(label, ": single-chain ESS is low or undefined; inspect mixing and Monte Carlo error.")
  } else {
    if (fits[[1]]$fit$convergence != 0L) warning(label, ": Chen optimizer did not report convergence.")
  }
  if (adjustment != "unadjusted") {
    beta <- do.call(rbind, lapply(fits, function(z) z$fit[["beta"]]))
    variables <- if (adjustment == "inside_f") linear_only else colnames(C)
    write.csv(data.frame(covariate = variables, estimate = colMeans(beta)),
              file.path(out_dir, paste0(label, "_linear_coefficients.csv")), row.names = FALSE)
  }
}
write.csv(results, file.path(out_dir, "method_comparison.csv"), row.names = FALSE)

# Here, compare all five versions on the same participants. Lower RMSE is better.
# Left: mean +/- SD of ten fold RMSEs; Chen bandwidth is tuned, BART settings are fixed.
# Right: observed test RMSE +/- participant-bootstrap SD (not fold SD or a CI).
# Bootstrap SD describes test-sample uncertainty with the fitted models fixed;
plot_rmse_comparison <- function(results) {
  labels <- c("Chen: unadjusted", "Chen: linear covariates",
              "mimBART: unadjusted", "mimBART: linear covariates",
              "mimBART: APOE4/sex/race in f")
  expected <- c("Chen_unadjusted", "Chen_linear", "mimBART_unadjusted",
                "mimBART_linear", "mimBART_inside_f")
  stopifnot(nrow(results) == 5L,
            identical(paste(results$method, results$adjustment, sep = "_"), expected))
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(mfrow = c(1, 2), mar = c(6, 11, 4, 1))
  colors <- c(rep("#B45A30", 2), rep("#246A96", 3))
  position <- 5:1
  panels <- list(
    list(mean = results$tuning_cv_rmse_mean, sd = results$tuning_cv_rmse_sd,
         title = "10-fold CV on training data", note = "Mean fold RMSE +/- fold SD; Chen tuned, BART fixed"),
    list(mean = results$test_rmse, sd = results$test_bootstrap_sd,
         title = "Held-out 10% test set", note = "Test RMSE +/- bootstrap SD; fitted models fixed")
  )
  bounds <- unlist(lapply(panels, function(p) c(p$mean - p$sd, p$mean + p$sd)))
  limits <- range(c(0, bounds))
  limits[2] <- limits[2] + max(diff(limits) * .08, .001)
  for (p in panels) {
    plot(p$mean, position, type = "n", xlim = limits, ylim = c(.5, 5.5),
         yaxt = "n", ylab = "", xlab = "", main = p$title)
    abline(h = position, col = "grey90", lty = 3)
    segments(p$mean - p$sd, position, p$mean + p$sd, position, col = colors, lwd = 2)
    points(p$mean, position, pch = 19, col = colors, cex = 1.2)
    axis(2, at = position, labels = labels, las = 1, tick = FALSE, cex.axis = .85)
    mtext("RMSE", side = 1, line = 2.5, cex = .9)
    mtext(p$note, side = 1, line = 4.2, cex = .8)
  }
}
pdf(file.path(out_dir, "rmse_comparison.pdf"), width = 15, height = 5.5)
plot_rmse_comparison(results)
dev.off()
png(file.path(out_dir, "rmse_comparison.png"), width = 2400, height = 880, res = 160)
plot_rmse_comparison(results)
dev.off()
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
print(results)
message("Analysis complete. Results saved in: ", out_dir)
completion_ting()