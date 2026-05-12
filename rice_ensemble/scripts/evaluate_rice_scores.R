#!/usr/bin/env Rscript

.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.script_dir <- if (length(.file_arg) == 0) getwd() else dirname(normalizePath(sub("^--file=", "", .file_arg[[1]])))
source(file.path(.script_dir, "rice_utils.R"))

usage <- function() {
  cat(
    "Evaluate final RICE common- and rare-variant PRS scores\n\n",
    "Required arguments:\n",
    "  --data PATH              Validation table containing outcome, PRS, and covariates\n",
    "  --id-col NAME            Individual/sample identifier column\n",
    "  --outcome-col NAME       Phenotype column\n",
    "  --cv-col NAME            RICE-CV score column\n",
    "  --out-dir DIR            Output directory\n\n",
    "Optional arguments:\n",
    "  --rv-col NAME            RICE-RV score column; omit to evaluate RICE-CV only\n",
    "  --covariate-cols A,B     Covariates for final regression\n",
    "  --standardize-by A,B     Covariates used to residualize PRS before scaling, e.g. PCs\n",
    "  --trait-type TYPE        continuous or binary [continuous]\n",
    "  --prefix NAME            Output filename prefix [rice]\n",
    "  --help                   Show this help text\n\n",
    "For continuous traits, the outcome and PRSs are standardized and the reported\n",
    "PRS coefficients match the paper's beta-per-SD metric. For binary traits, the\n",
    "script fits covariate-adjusted logistic regression and reports AUC.\n",
    sep = ""
  )
}

args <- parse_cli_args()
if (has_help(args)) {
  usage()
  quit(save = "no", status = 0)
}

data_path <- arg_value(args, "data", required = TRUE)
id_col <- arg_value(args, "id-col", required = TRUE)
outcome_col <- arg_value(args, "outcome-col", required = TRUE)
cv_col <- arg_value(args, "cv-col", required = TRUE)
rv_col <- arg_value(args, "rv-col", default = NULL)
out_dir <- arg_value(args, "out-dir", required = TRUE)
trait_type <- arg_value(args, "trait-type", default = "continuous")
prefix <- arg_value(args, "prefix", default = "rice")
covariate_cols <- split_list(arg_value(args, "covariate-cols", default = ""))
standardize_by <- split_list(arg_value(args, "standardize-by", default = ""))

if (!trait_type %in% c("continuous", "binary")) {
  stop_msg("--trait-type must be continuous or binary")
}

score_cols <- cv_col
if (!is.null(rv_col) && nzchar(rv_col)) {
  score_cols <- c(score_cols, rv_col)
}

data <- read_table_auto(data_path)
ensure_columns(data, c(id_col, outcome_col, score_cols, covariate_cols, standardize_by), "validation data")
data <- drop_incomplete(data, c(id_col, outcome_col, score_cols, covariate_cols, standardize_by), "validation data")

score_features <- residualize_and_standardize_features(data, data, score_cols, standardize_by)
analysis <- data
for (score in score_cols) {
  analysis[[paste0(score, "_std")]] <- score_features$train[[score]]
}

if (trait_type == "continuous") {
  y_stats <- standardize_from_training(as.numeric(analysis[[outcome_col]]))
  analysis[[paste0(outcome_col, "_std")]] <- y_stats$train
  response <- paste0(outcome_col, "_std")
  predictors <- c(paste0(score_cols, "_std"), covariate_cols)
  fit <- stats::lm(make_formula(response, predictors), data = analysis)
  coefficient_table <- as.data.frame(summary(fit)$coefficients)
  coefficient_table$term <- row.names(coefficient_table)
  row.names(coefficient_table) <- NULL
  coefficient_table <- coefficient_table[, c("term", setdiff(names(coefficient_table), "term"))]
  metrics <- data.frame(
    metric = c("n", "r_squared", "adjusted_r_squared"),
    value = c(nrow(analysis), summary(fit)$r.squared, summary(fit)$adj.r.squared),
    stringsAsFactors = FALSE
  )
} else {
  predictors <- c(paste0(score_cols, "_std"), covariate_cols)
  fit <- stats::glm(make_formula(outcome_col, predictors), data = analysis, family = stats::binomial())
  coefficient_table <- as.data.frame(summary(fit)$coefficients)
  coefficient_table$term <- row.names(coefficient_table)
  row.names(coefficient_table) <- NULL
  coefficient_table <- coefficient_table[, c("term", setdiff(names(coefficient_table), "term"))]
  predicted <- stats::predict(fit, newdata = analysis, type = "response")
  metrics <- data.frame(
    metric = c("n", "auc"),
    value = c(nrow(analysis), auc_rank(analysis[[outcome_col]], predicted)),
    stringsAsFactors = FALSE
  )
}

standardized_scores <- analysis[, c(id_col, paste0(score_cols, "_std")), drop = FALSE]
names(standardized_scores) <- c(id_col, paste0(score_cols, "_standardized"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_table_auto(coefficient_table, file.path(out_dir, paste0(prefix, "_final_regression_coefficients.tsv")))
write_table_auto(metrics, file.path(out_dir, paste0(prefix, "_metrics.tsv")))
write_table_auto(score_features$parameters, file.path(out_dir, paste0(prefix, "_score_standardization.tsv")))
write_table_auto(standardized_scores, file.path(out_dir, paste0(prefix, "_standardized_scores.tsv")))
saveRDS(fit, file.path(out_dir, paste0(prefix, "_final_model.rds")))

message("Wrote RICE evaluation outputs to ", out_dir)
