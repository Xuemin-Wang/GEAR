stop_msg <- function(...) {
  stop(paste0(...), call. = FALSE)
}

script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) == 0) {
    return(getwd())
  }
  dirname(normalizePath(sub("^--file=", "", file_arg[[1]])))
}

parse_cli_args <- function() {
  raw <- commandArgs(trailingOnly = TRUE)
  args <- list()
  i <- 1
  while (i <= length(raw)) {
    key <- raw[[i]]
    if (!startsWith(key, "--")) {
      stop_msg("Unexpected positional argument: ", key)
    }
    key <- sub("^--", "", key)
    if (grepl("=", key, fixed = TRUE)) {
      parts <- strsplit(key, "=", fixed = TRUE)[[1]]
      args[[parts[[1]]]] <- paste(parts[-1], collapse = "=")
      i <- i + 1
    } else if (i == length(raw) || startsWith(raw[[i + 1]], "--")) {
      args[[key]] <- TRUE
      i <- i + 1
    } else {
      args[[key]] <- raw[[i + 1]]
      i <- i + 2
    }
  }
  args
}

has_help <- function(args) {
  isTRUE(args[["help"]]) || isTRUE(args[["h"]])
}

arg_value <- function(args, key, default = NULL, required = FALSE) {
  value <- args[[key]]
  if (is.null(value) || identical(value, "")) {
    if (required) {
      stop_msg("Missing required argument --", key)
    }
    return(default)
  }
  value
}

split_list <- function(value, default = character()) {
  if (is.null(value) || identical(value, "") || identical(value, TRUE)) {
    return(default)
  }
  parts <- trimws(unlist(strsplit(value, ",", fixed = TRUE)))
  parts[nzchar(parts)]
}

read_table_auto <- function(path) {
  if (!file.exists(path)) {
    stop_msg("Input file does not exist: ", path)
  }
  extension <- tolower(tools::file_ext(path))
  if (extension == "csv") {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
}

write_table_auto <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  extension <- tolower(tools::file_ext(path))
  if (extension == "csv") {
    write.csv(data, path, row.names = FALSE, quote = TRUE)
  } else {
    write.table(data, path, row.names = FALSE, quote = FALSE, sep = "\t")
  }
}

ensure_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop_msg(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

drop_incomplete <- function(data, columns, label) {
  keep <- stats::complete.cases(data[, columns, drop = FALSE])
  dropped <- sum(!keep)
  if (dropped > 0) {
    message(label, ": dropping ", dropped, " rows with missing analysis values")
  }
  data[keep, , drop = FALSE]
}

backtick <- function(name) {
  paste0("`", gsub("`", "\\\\`", name), "`")
}

make_formula <- function(response, predictors) {
  if (length(predictors) == 0) {
    stats::as.formula(paste(backtick(response), "~ 1"))
  } else {
    stats::as.formula(
      paste(backtick(response), "~", paste(vapply(predictors, backtick, ""), collapse = " + "))
    )
  }
}

standardize_from_training <- function(train_values, new_values = NULL) {
  center <- mean(train_values)
  scale_value <- stats::sd(train_values)
  if (is.na(scale_value) || scale_value == 0) {
    scale_value <- 1
  }
  result <- list(
    train = as.numeric((train_values - center) / scale_value),
    center = center,
    scale = scale_value
  )
  if (!is.null(new_values)) {
    result$new <- as.numeric((new_values - center) / scale_value)
  }
  result
}

standardize_feature_frames <- function(train, validation, feature_cols) {
  transformed_train <- train[, feature_cols, drop = FALSE]
  transformed_validation <- validation[, feature_cols, drop = FALSE]
  parameters <- data.frame(
    feature = feature_cols,
    center = NA_real_,
    scale = NA_real_,
    stringsAsFactors = FALSE
  )

  for (feature in feature_cols) {
    stats <- standardize_from_training(train[[feature]], validation[[feature]])
    transformed_train[[feature]] <- stats$train
    transformed_validation[[feature]] <- stats$new
    parameters[parameters$feature == feature, "center"] <- stats$center
    parameters[parameters$feature == feature, "scale"] <- stats$scale
  }

  list(train = transformed_train, validation = transformed_validation, parameters = parameters)
}

residualize_and_standardize_features <- function(train, validation, feature_cols, adjust_cols) {
  transformed_train <- train[, feature_cols, drop = FALSE]
  transformed_validation <- validation[, feature_cols, drop = FALSE]
  parameters <- data.frame(
    feature = feature_cols,
    center = NA_real_,
    scale = NA_real_,
    adjustment = paste(adjust_cols, collapse = ","),
    stringsAsFactors = FALSE
  )

  for (feature in feature_cols) {
    if (length(adjust_cols) == 0) {
      train_residual <- train[[feature]]
      validation_residual <- validation[[feature]]
    } else {
      fit <- stats::lm(make_formula(feature, adjust_cols), data = train)
      train_residual <- stats::residuals(fit)
      validation_residual <- validation[[feature]] - stats::predict(fit, newdata = validation)
    }

    stats <- standardize_from_training(train_residual, validation_residual)
    transformed_train[[feature]] <- stats$train
    transformed_validation[[feature]] <- stats$new
    parameters[parameters$feature == feature, "center"] <- stats$center
    parameters[parameters$feature == feature, "scale"] <- stats$scale
  }

  list(train = transformed_train, validation = transformed_validation, parameters = parameters)
}

residualize_outcome <- function(data, outcome_col, adjust_cols, trait_type) {
  if (length(adjust_cols) == 0) {
    return(as.numeric(data[[outcome_col]]))
  }
  formula <- make_formula(outcome_col, adjust_cols)
  if (trait_type == "binary") {
    fit <- stats::glm(formula, data = data, family = stats::binomial())
    return(stats::residuals(fit, type = "response"))
  }
  fit <- stats::lm(formula, data = data)
  as.numeric(stats::residuals(fit))
}

load_required_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop_msg(
      "Required R package '", package, "' is not installed. ",
      "Run: Rscript rice_ensemble/requirements.R"
    )
  }
}

SL.glmnet_lasso <- function(Y, X, newX, family, obsWeights, id, ...) {
  SuperLearner::SL.glmnet(
    Y = Y,
    X = X,
    newX = newX,
    family = family,
    obsWeights = obsWeights,
    id = id,
    alpha = 1,
    ...
  )
}

SL.glmnet_ridge <- function(Y, X, newX, family, obsWeights, id, ...) {
  SuperLearner::SL.glmnet(
    Y = Y,
    X = X,
    newX = newX,
    family = family,
    obsWeights = obsWeights,
    id = id,
    alpha = 0,
    ...
  )
}

fit_superlearner_ensemble <- function(y, x, trait_type, folds, seed) {
  load_required_package("SuperLearner")
  load_required_package("glmnet")

  family <- if (trait_type == "binary") stats::binomial() else stats::gaussian()
  folds <- min(as.integer(folds), nrow(x))
  if (folds < 2) {
    stop_msg("SuperLearner requires at least two complete observations")
  }

  if (trait_type == "binary") {
    observed <- sort(unique(stats::na.omit(y)))
    if (!all(observed %in% c(0, 1))) {
      stop_msg("Binary outcomes must be encoded as 0/1")
    }
  }

  set.seed(as.integer(seed))
  SuperLearner::SuperLearner(
    Y = y,
    X = as.data.frame(x, check.names = FALSE),
    family = family,
    SL.library = c("SL.glmnet_lasso", "SL.glmnet_ridge"),
    cvControl = list(V = folds),
    method = "method.NNLS",
    verbose = FALSE
  )
}

predict_superlearner <- function(fit, x) {
  prediction <- stats::predict(fit, newdata = as.data.frame(x, check.names = FALSE), onlySL = TRUE)
  as.numeric(prediction$pred)
}

standardize_score_pair <- function(train_scores, validation_scores) {
  stats <- standardize_from_training(train_scores, validation_scores)
  list(
    train = stats$train,
    validation = stats$new,
    center = stats$center,
    scale = stats$scale
  )
}

auc_rank <- function(y, score) {
  y <- as.numeric(y)
  if (!all(y %in% c(0, 1))) {
    stop_msg("AUC requires a 0/1 outcome")
  }
  positives <- sum(y == 1)
  negatives <- sum(y == 0)
  if (positives == 0 || negatives == 0) {
    return(NA_real_)
  }
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[y == 1]) - positives * (positives + 1) / 2) / (positives * negatives)
}
