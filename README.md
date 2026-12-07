# Chen-style functional single-index regression

`chen_fsim.R` details the implementation of a single-index functional regression model proposed by Chen et al. (2011). To be specific, it predicts a scalar outcome from a functional predictor, such as a daily exposure curve. The model represents each curve by its functional principal component scores, combines those scores into a single index, and fits a kernel smoother to estimate how the outcome varies along that index.

The script can start from existing scores or estimate the FPCA basis directly from training curves. Sourcing the file loads the functions.

## Quick start with existing scores

This example runs in base R. It fits a nonlinear response using 60 training observations and predicts the remaining 20.

```r
source("chen_fsim.R")

set.seed(42)
Z <- matrix(rnorm(80 * 2), ncol = 2)
y <- sin(Z[, 1] - 0.5 * Z[, 2]) + rnorm(80, sd = 0.15)
train <- 1:60
test <- 61:80

fit <- fit_chen_score_model(Z[train, , drop = FALSE], y[train], seed = 42)
pred <- predict_chen_score_model(
  fit, Z[test, , drop = FALSE], kernel = "epanechnikov"
)

head(pred)
fit$selection_table
```

When using existing scores, project new observations onto the training basis and preserve the score-column order. Pass the fitted kernel explicitly to `predict_chen_score_model()` because the score-level fit does not store its name.

## Fit directly from curves

Install `fdapace` with `install.packages("fdapace")`. Supply a numeric matrix with one curve per row and one time point per column. The time grid must follow the same order as the columns.

The example below continues with the training and test observations above.

```r
tgrid <- seq(0, 1, length.out = 41)
X <- outer(Z[, 1], sin(2 * pi * tgrid)) +
     outer(Z[, 2], cos(2 * pi * tgrid))

curve_fit <- fit_chen_fsim(
  X[train, , drop = FALSE], y[train], tgrid, seed = 42
)
curve_pred <- predict_fsir_on_curves(
  curve_fit, X[test, , drop = FALSE], tgrid
)

head(curve_pred)
plot(tgrid, curve_fit$beta_hat, type = "l",
     xlab = "Time", ylab = "Index weight")
```

By default, FPCA targets 99% of training-curve variance with a cap of 20 components. The model selects the index direction and bandwidth using a leave-one-out prediction criterion. The default kernel is Epanechnikov. A Gaussian kernel is also available.

## Interpreting the fit

| Object | Meaning |
| --- | --- |
| `fit$b` | Unit direction used to combine the score columns. |
| `fit$eta` | Estimated index for each training observation. |
| `fit$selection_table` | Candidate bandwidths, leave-one-out objective values and selected bandwidth. |
| `curve_fit$beta_hat` | Estimated index weight at each point on the original time grid. |

The weight function describes how different parts of the curve contribute to the index. The smoother describes how the predicted outcome changes with that index.

## Bootstrap the weight function

`bootstrap_chen_fsim()` resamples paired curves and outcomes, refits both FPCA and the regression, and aligns each estimated weight function to the original fit.

```r
boot <- bootstrap_chen_fsim(
  X[train, , drop = FALSE], y[train], tgrid,
  n_boot = 20L, seed = 42, cores = 1L
)

c(requested = boot$n_boot, successful = boot$n_boot_success)
```

The example uses 20 resamples. The function default is 200. `boot$beta_q025` and `boot$beta_q975` give pointwise bootstrap percentiles over successful refits. Use `cores = 1L` on Windows.


# Predicting K1 from PM2.5 exposure curves

`bfda.R` compares five models (Chen unadjusted, Chen adjusted, mimBART adjusted, mimBART linear, and mimBART unadjusted) for predicting the clinical outcome `K1` from a participant's PM2.5 exposure profile. The default profile contains 24 hourly measurements. Each model uses functional principal component analysis (FPCA) to represent the curve and learns a single exposure index from the resulting scores. Unfortunately, I am not able to provide the clinical data here, but generating synthetic data of identical patterns could be possible.

## Models

| Specification | Chen kernel regression | mimBART |
| --- | --- | --- |
| Unadjusted | Exposure index only | Exposure index only |
| Linear adjustment | Exposure index plus six linear covariate effects | Exposure index plus the same six linear effects |
| Mixed adjustment (`inside_f`) | — | The trees use the index, APOE4, sex and race. Age, education and `air_clin_diff` enter linearly. |

## Requirements and inputs

The analysis requires `fdapace`, `posterior`, the companion script `chen_fsim.R`, and the project-specific build of `mimBart` that exports `gfsim_bart_mixed`. Unfortunately, I am not able to provide the source of mimBART as it is currently under active development.

| Default input file | Required columns |
| --- | --- |
| `complete_clinical.rds` | `ID`, `airDate`, `K1`, `EDUC`, `BIRTH`, `cdr`, `air_clin_diff`, `sex`, `apoe`, `race` |
| `air_pollution/day_mean_by_hour.rds` | `id`, `airDate`, `hour` (0–23), `PM2.5` |

Before running, set `research_dir` to the directory containing the clinical file and the `air_pollution` folder. Set `private_library` to the R library containing the extended `mimBart` build. If both R scripts are in the working directory, set `chen_script <- normalizePath("chen_fsim.R")`.

```sh
Rscript bfda.R
```

## Cohort and evaluation

The script selects each participant's latest clinical visit, then keeps participants with **`cdr == 0`**, complete clinical covariates and a complete exposure curve. The header comment and the output folder label `age_CDRnonzero` describe the opposite CDR rule. The file `clinical_eligibility.csv` records the rule actually applied.

Each visit is matched to the nearest recording date. A tie favors the earlier date. All five models use the same participant-level split, with 90% for training and 10% for final testing.

Ten-fold cross-validation within the training set selects the Chen bandwidth and evaluates the fixed mimBART settings. FPCA is fitted again inside each training fold, retaining enough components to explain 99.99% of the training-curve variation.

## Reading the results

Start with `method_comparison.csv`. It contains one row per model and reports root mean squared error (RMSE) in the original units of `K1`. Lower values indicate smaller prediction errors.

| Output | Contents |
| --- | --- |
| `rmse_comparison.png` and `.pdf` | Cross-validation and held-out test RMSE for all five models. |
| `cv_folds.csv` | RMSE for each training fold at the selected settings. |
| `fpca_summary.csv` and `reconstruction.pdf` | Number of retained components, variance explained and example curve reconstructions. |

In the comparison plot, cross-validation error bars show the standard deviation across folds. Test error bars show the standard deviation over 2,000 bootstrap resamples of test participants, with predictions held fixed. The output directory also contains participant IDs, dates, clinical outcomes and exposure curves.
