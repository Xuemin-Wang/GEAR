# RICE ensemble-learning scripts

This directory contains reproducible scripts for the ensemble-learning parts of
RICE, the framework described in:

> Williams J, Chen T, Hua X, Wong W, Yu K, Kraft P, Li X, Zhang H.
> "Integrating Common and Rare Variants Improves Polygenic Risk Prediction
> Across Diverse Populations." medRxiv 2024.11.05.24316779.

The preprint describes two SuperLearner-based ensembles:

1. **RICE-CV** combines common-variant PRSs from methods such as CT, LDpred2,
   Lassosum2, CT-SLEB, JointPRS, or PROSPER.
2. **RICE-RV** selects rare-variant sets, collapses them into burden scores, and
   ensembles those scores after STAAR/STAARpipeline association testing.

The scripts here implement those ensemble steps with the R `SuperLearner`
package using LASSO and ridge `glmnet` learners, matching the learners reported
in the paper. They assume the upstream genetic analyses have already produced
candidate PRS columns and/or rare-variant burden score tables.

## Install dependencies

```bash
Rscript rice_ensemble/requirements.R
```

Required R packages:

- `SuperLearner`
- `glmnet`

## Input conventions

Tables can be tab-delimited (`.tsv`, `.txt`) or comma-delimited (`.csv`). Column
names are preserved exactly.

Common inputs:

- `id_col`: individual/sample ID shared by all files.
- `outcome_col`: phenotype in the tuning data.
- Candidate PRS columns for RICE-CV, or burden score columns for RICE-RV.
- Optional covariates such as top PCs, sex, age, and age squared.

The scripts do not run CT, LDpred2, Lassosum2, JointPRS, PROSPER, or
STAARpipeline. Use those tools first, then pass their output scores to these
ensemble scripts.

## 1. Common-variant ensemble (RICE-CV)

```bash
Rscript rice_ensemble/scripts/run_rice_cv_ensemble.R \
  --tuning data/tuning_common_prs.tsv \
  --validation data/validation_common_prs.tsv \
  --id-col IID \
  --outcome-col HDL \
  --prs-cols CT,LDpred2,Lassosum2 \
  --adjust-cols PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \
  --trait-type continuous \
  --out-dir results/hdl/rice_cv
```

Outputs:

- `rice_cv_tuning_predictions.tsv`
- `rice_cv_validation_predictions.tsv`
- `rice_cv_superlearner_weights.tsv`
- `rice_cv_feature_standardization.tsv`
- `rice_cv_model.rds`

`--adjust-cols` residualizes and standardizes candidate PRSs using the tuning
set, then applies the same residualization/scaling to validation data. This
supports the regression-based ancestry adjustment described in the paper.

## 2. Rare-variant ensemble (RICE-RV)

With STAAR/STAARpipeline set-level results:

```bash
Rscript rice_ensemble/scripts/run_rice_rv_ensemble.R \
  --tuning-data data/tuning_phenotypes.tsv \
  --validation-data data/validation_phenotypes.tsv \
  --tuning-burdens data/tuning_burdens.tsv \
  --validation-burdens data/validation_burdens.tsv \
  --association-results data/staar_burden_results.tsv \
  --set-id-col set_id \
  --pvalue-col STAAR_Burden_pvalue \
  --pvalue-threshold 1e-3 \
  --id-col IID \
  --outcome-col HDL \
  --residualize-outcome-by rice_cv,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,sex,age,age_squared \
  --trait-type continuous \
  --out-dir results/hdl/rice_rv
```

Or with an explicit list of burden columns:

```bash
Rscript rice_ensemble/scripts/run_rice_rv_ensemble.R \
  --tuning-data data/tuning_phenotypes.tsv \
  --validation-data data/validation_phenotypes.tsv \
  --tuning-burdens data/tuning_burdens.tsv \
  --validation-burdens data/validation_burdens.tsv \
  --burden-cols APOC3_mask1,APOB_mask2,LDLR_mask1 \
  --id-col IID \
  --outcome-col HDL \
  --trait-type continuous \
  --out-dir results/hdl/rice_rv
```

Outputs:

- `rice_rv_tuning_predictions.tsv`
- `rice_rv_validation_predictions.tsv`
- `rice_rv_superlearner_weights.tsv`
- `rice_rv_selected_sets.tsv`
- `rice_rv_feature_standardization.tsv`
- `rice_rv_model.rds`

By default, rare-variant sets are retained at `p < 1e-3`, as described in the
paper for STAAR-Burden results. If `--residualize-outcome-by` is provided, the
RICE-RV ensemble is trained on residuals after those variables, which is useful
when modeling rare-variant signal independent of RICE-CV and baseline
covariates.

## 3. Final RICE evaluation

Merge validation phenotype/covariate data with `rice_cv` and `rice_rv` columns,
then run:

```bash
Rscript rice_ensemble/scripts/evaluate_rice_scores.R \
  --data results/hdl/validation_with_rice_scores.tsv \
  --id-col IID \
  --outcome-col HDL \
  --cv-col rice_cv \
  --rv-col rice_rv \
  --covariate-cols sex,age,age_squared,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \
  --standardize-by PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \
  --trait-type continuous \
  --out-dir results/hdl/evaluation
```

Outputs:

- `rice_final_regression_coefficients.tsv`
- `rice_metrics.tsv`
- `rice_score_standardization.tsv`
- `rice_standardized_scores.tsv`
- `rice_final_model.rds`

For continuous traits, the evaluation script standardizes the outcome and PRSs
and reports the covariate-adjusted coefficients for RICE-CV and RICE-RV. These
coefficients correspond to the beta-per-SD metric reported in the paper. For
binary traits, it fits logistic regression and reports AUC.

## Notes and limitations

- These scripts reproduce the ensemble-learning layer, not the full biobank
  pipeline. GWAS, PRS method runs, rare-variant annotation, and
  STAARpipeline analyses must be run separately.
- The paper uses independent training, tuning, and validation splits. These
  scripts fit ensemble models on tuning data and evaluate on validation data.
- Binary traits must be encoded as `0`/`1`.
- For RICE-RV, burden score column names must match `set_id` values when using
  `--association-results`.
