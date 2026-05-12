cran_packages <- c("SuperLearner", "glmnet")

missing_packages <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) == 0) {
  message("All RICE ensemble dependencies are already installed.")
} else {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
