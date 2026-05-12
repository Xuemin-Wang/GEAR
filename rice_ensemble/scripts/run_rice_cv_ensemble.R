#!/usr/bin/env Rscript

.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.script_dir <- if (length(.file_arg) == 0) getwd() else dirname(normalizePath(sub("^--file=", "", .file_arg[[1]])))
source(file.path(.script_dir, "rice_utils.R"))

usage <- function() {
  cat(
    "Run RICE-CV common-variant PRS ensemble\n\n",
    "Required arguments:\n",
    "  --tuning PATH            Tuning table with ID, outcome, and candidate PRS columns\n",
    "  --validation PATH        Validation table with the same candidate PRS columns\n",
    "  --id-col NAME            Individual/sample identifier column\n",
    "  --outcome-col NAME       Phenotype column in the tuning table\n",
    "  --prs-cols A,B,C         Candidate common-variant PRS columns\n",
    "  --out-dir DIR            Output directory\n\n",
    "Optional arguments:\n",
    "  --trait-type TYPE        continuous or binary [continuous]\n",
    "  --adjust-cols A,B        Columns used to residualize/standardize candidate PRSs\n",
    "  --prefix NAME            Output filename prefix [rice_cv]\n",
    "  --folds N                SuperLearner cross-validation folds [10]\n",
    "  --seed N                 Random seed [1]\n",
    "  --help                   Show this help text\n\n",
    "The script combines candidate PRSs with SuperLearner using glmnet LASSO and\n",
    "ridge base learners, matching the ensemble step described for RICE-CV.\n",
    sep = ""
  )
}

args <- parse_cli_args()
if (has_help(args)) {
  usage()
  quit(save = "no", status = 0)
}

tuning_path <- arg_value(args, "tuning", required = TRUE)
validation_path <- arg_value(args, "validation", required = TRUE)
id_col <- arg_value(args, "id-col", required = TRUE)
outcome_col <- arg_value(args, "outcome-col", required = TRUE)
prs_cols <- split_list(arg_value(args, "prs-cols", required = TRUE))
out_dir <- arg_value(args, "out-dir", required = TRUE)
trait_type <- arg_value(args, "trait-type", default = "continuous")
prefix <- arg_value(args, "prefix", default = "rice_cv")
folds <- as.integer(arg_value(args, "folds", default = "10"))
seed <- as.integer(arg_value(args, "seed", default = "1"))
adjust_cols <- split_list(arg_value(args, "adjust-cols", default = ""))

if (!trait_type %in% c("continuous", "binary")) {
  stop_msg("--trait-type must be continuous or binary")
}
if (length(prs_cols) == 0) {
  stop_msg("--prs-cols must contain at least one PRS column")
}

tuning <- read_table_auto(tuning_path)
validation <- read_table_auto(validation_path)

ensure_columns(tuning, c(id_col, outcome_col, prs_cols, adjust_cols), "tuning table")
ensure_columns(validation, c(id_col, prs_cols, adjust_cols), "validation table")

tuning <- drop_incomplete(tuning, c(id_col, outcome_col, prs_cols, adjust_cols), "tuning table")
validation <- drop_incomplete(validation, c(id_col, prs_cols, adjust_cols), "validation table")

features <- residualize_and_standardize_features(tuning, validation, prs_cols, adjust_cols)
y <- as.numeric(tuning[[outcome_col]])

fit <- fit_superlearner_ensemble(
  y = y,
  x = features$train,
  trait_type = trait_type,
  folds = folds,
  seed = seed
)

tuning_raw <- predict_superlearner(fit, features$train)
validation_raw <- predict_superlearner(fit, features$validation)
score_stats <- standardize_score_pair(tuning_raw, validation_raw)

tuning_predictions <- data.frame(
  id = tuning[[id_col]],
  rice_cv_raw = tuning_raw,
  rice_cv = score_stats$train,
  stringsAsFactors = FALSE
)
names(tuning_predictions)[[1]] <- id_col

validation_predictions <- data.frame(
  id = validation[[id_col]],
  rice_cv_raw = validation_raw,
  rice_cv = score_stats$validation,
  stringsAsFactors = FALSE
)
names(validation_predictions)[[1]] <- id_col

weights <- data.frame(
  learner = names(fit$coef),
  weight = as.numeric(fit$coef),
  stringsAsFactors = FALSE
)

model <- list(
  paper = "RICE common-variant ensemble: SuperLearner with LASSO and ridge glmnet learners",
  id_col = id_col,
  outcome_col = outcome_col,
  prs_cols = prs_cols,
  adjust_cols = adjust_cols,
  trait_type = trait_type,
  feature_parameters = features$parameters,
  score_center = score_stats$center,
  score_scale = score_stats$scale,
  superlearner = fit
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_table_auto(tuning_predictions, file.path(out_dir, paste0(prefix, "_tuning_predictions.tsv")))
write_table_auto(validation_predictions, file.path(out_dir, paste0(prefix, "_validation_predictions.tsv")))
write_table_auto(weights, file.path(out_dir, paste0(prefix, "_superlearner_weights.tsv")))
write_table_auto(features$parameters, file.path(out_dir, paste0(prefix, "_feature_standardization.tsv")))
saveRDS(model, file.path(out_dir, paste0(prefix, "_model.rds")))

message("Wrote RICE-CV ensemble outputs to ", out_dir)
