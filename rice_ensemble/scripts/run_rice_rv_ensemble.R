#!/usr/bin/env Rscript

.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.script_dir <- if (length(.file_arg) == 0) getwd() else dirname(normalizePath(sub("^--file=", "", .file_arg[[1]])))
source(file.path(.script_dir, "rice_utils.R"))

usage <- function() {
  cat(
    "Run RICE-RV rare-variant burden ensemble\n\n",
    "Required arguments:\n",
    "  --tuning-data PATH             Tuning phenotype/covariate table\n",
    "  --validation-data PATH         Validation phenotype/covariate table or ID table\n",
    "  --tuning-burdens PATH          Tuning burden-score table\n",
    "  --validation-burdens PATH      Validation burden-score table\n",
    "  --id-col NAME                  Individual/sample identifier column\n",
    "  --outcome-col NAME             Phenotype column in the tuning table\n",
    "  --out-dir DIR                  Output directory\n\n",
    "Choose rare-variant burden columns with one of:\n",
    "  --association-results PATH     STAAR/STAARpipeline set-level results\n",
    "  --set-id-col NAME              Set ID column in association results [set_id]\n",
    "  --pvalue-col NAME              Burden p-value column [p_value]\n",
    "  --pvalue-threshold X           Inclusion threshold [1e-3]\n",
    "or:\n",
    "  --burden-cols A,B,C            Explicit burden columns to model\n\n",
    "Optional arguments:\n",
    "  --trait-type TYPE              continuous or binary [continuous]\n",
    "  --residualize-outcome-by A,B   Fit RV model to residuals after these covariates\n",
    "  --prefix NAME                  Output filename prefix [rice_rv]\n",
    "  --folds N                      SuperLearner cross-validation folds [10]\n",
    "  --seed N                       Random seed [1]\n",
    "  --help                         Show this help text\n\n",
    "The script filters rare-variant sets at p < 1e-3 by default, uses their\n",
    "collapsed burden scores, and combines them with SuperLearner LASSO/ridge\n",
    "learners to reproduce the RICE-RV ensemble-learning step.\n",
    sep = ""
  )
}

args <- parse_cli_args()
if (has_help(args)) {
  usage()
  quit(save = "no", status = 0)
}

tuning_data_path <- arg_value(args, "tuning-data", required = TRUE)
validation_data_path <- arg_value(args, "validation-data", required = TRUE)
tuning_burdens_path <- arg_value(args, "tuning-burdens", required = TRUE)
validation_burdens_path <- arg_value(args, "validation-burdens", required = TRUE)
id_col <- arg_value(args, "id-col", required = TRUE)
outcome_col <- arg_value(args, "outcome-col", required = TRUE)
out_dir <- arg_value(args, "out-dir", required = TRUE)
trait_type <- arg_value(args, "trait-type", default = "continuous")
prefix <- arg_value(args, "prefix", default = "rice_rv")
folds <- as.integer(arg_value(args, "folds", default = "10"))
seed <- as.integer(arg_value(args, "seed", default = "1"))
residualize_by <- split_list(arg_value(args, "residualize-outcome-by", default = ""))

if (!trait_type %in% c("continuous", "binary")) {
  stop_msg("--trait-type must be continuous or binary")
}

tuning_data <- read_table_auto(tuning_data_path)
validation_data <- read_table_auto(validation_data_path)
tuning_burdens <- read_table_auto(tuning_burdens_path)
validation_burdens <- read_table_auto(validation_burdens_path)

ensure_columns(tuning_data, c(id_col, outcome_col, residualize_by), "tuning data")
ensure_columns(validation_data, id_col, "validation data")
ensure_columns(tuning_burdens, id_col, "tuning burden table")
ensure_columns(validation_burdens, id_col, "validation burden table")

explicit_burdens <- split_list(arg_value(args, "burden-cols", default = ""))
association_path <- arg_value(args, "association-results", default = NULL)

if (length(explicit_burdens) > 0) {
  burden_cols <- explicit_burdens
  selected_sets <- data.frame(set_id = burden_cols, p_value = NA_real_, stringsAsFactors = FALSE)
} else {
  if (is.null(association_path)) {
    stop_msg("Provide either --burden-cols or --association-results")
  }
  set_id_col <- arg_value(args, "set-id-col", default = "set_id")
  pvalue_col <- arg_value(args, "pvalue-col", default = "p_value")
  pvalue_threshold <- as.numeric(arg_value(args, "pvalue-threshold", default = "1e-3"))
  association_results <- read_table_auto(association_path)
  ensure_columns(association_results, c(set_id_col, pvalue_col), "association results")
  keep <- !is.na(association_results[[pvalue_col]]) & association_results[[pvalue_col]] < pvalue_threshold
  selected <- association_results[keep, , drop = FALSE]
  burden_cols <- as.character(selected[[set_id_col]])
  selected_sets <- data.frame(
    set_id = burden_cols,
    p_value = as.numeric(selected[[pvalue_col]]),
    stringsAsFactors = FALSE
  )
}

burden_cols <- unique(burden_cols)
if (length(burden_cols) == 0) {
  stop_msg("No rare-variant burden columns passed the selection criteria")
}
ensure_columns(tuning_burdens, burden_cols, "tuning burden table")
ensure_columns(validation_burdens, burden_cols, "validation burden table")

tuning <- merge(tuning_data, tuning_burdens[, c(id_col, burden_cols), drop = FALSE], by = id_col)
validation <- merge(validation_data, validation_burdens[, c(id_col, burden_cols), drop = FALSE], by = id_col)

if (nrow(tuning) == 0) {
  stop_msg("No overlapping IDs between tuning data and tuning burden table")
}
if (nrow(validation) == 0) {
  stop_msg("No overlapping IDs between validation data and validation burden table")
}

tuning <- drop_incomplete(tuning, c(id_col, outcome_col, residualize_by, burden_cols), "tuning merged data")
validation <- drop_incomplete(validation, c(id_col, burden_cols), "validation merged data")

features <- standardize_feature_frames(tuning, validation, burden_cols)
y <- residualize_outcome(tuning, outcome_col, residualize_by, trait_type)
model_trait_type <- if (length(residualize_by) > 0) "continuous" else trait_type

fit <- fit_superlearner_ensemble(
  y = y,
  x = features$train,
  trait_type = model_trait_type,
  folds = folds,
  seed = seed
)

tuning_raw <- predict_superlearner(fit, features$train)
validation_raw <- predict_superlearner(fit, features$validation)
score_stats <- standardize_score_pair(tuning_raw, validation_raw)

tuning_predictions <- data.frame(
  id = tuning[[id_col]],
  rice_rv_raw = tuning_raw,
  rice_rv = score_stats$train,
  stringsAsFactors = FALSE
)
names(tuning_predictions)[[1]] <- id_col

validation_predictions <- data.frame(
  id = validation[[id_col]],
  rice_rv_raw = validation_raw,
  rice_rv = score_stats$validation,
  stringsAsFactors = FALSE
)
names(validation_predictions)[[1]] <- id_col

weights <- data.frame(
  learner = names(fit$coef),
  weight = as.numeric(fit$coef),
  stringsAsFactors = FALSE
)

model <- list(
  paper = "RICE rare-variant ensemble: selected burden scores with SuperLearner LASSO and ridge glmnet learners",
  id_col = id_col,
  outcome_col = outcome_col,
  burden_cols = burden_cols,
  residualize_outcome_by = residualize_by,
  trait_type = trait_type,
  model_trait_type = model_trait_type,
  feature_parameters = features$parameters,
  score_center = score_stats$center,
  score_scale = score_stats$scale,
  superlearner = fit
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_table_auto(tuning_predictions, file.path(out_dir, paste0(prefix, "_tuning_predictions.tsv")))
write_table_auto(validation_predictions, file.path(out_dir, paste0(prefix, "_validation_predictions.tsv")))
write_table_auto(weights, file.path(out_dir, paste0(prefix, "_superlearner_weights.tsv")))
write_table_auto(selected_sets, file.path(out_dir, paste0(prefix, "_selected_sets.tsv")))
write_table_auto(features$parameters, file.path(out_dir, paste0(prefix, "_feature_standardization.tsv")))
saveRDS(model, file.path(out_dir, paste0(prefix, "_model.rds")))

message("Wrote RICE-RV ensemble outputs to ", out_dir)
