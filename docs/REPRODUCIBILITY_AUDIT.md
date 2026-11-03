# Reproducibility audit — action required before journal deposit

This is a **curated extraction**, not a verified end-to-end reproduction.
No source datasets or Stan model were included in the upload, and the full
analyses were not executed. All scientific calculations were preserved in
extracted scripts; only quoted absolute Windows paths were replaced where
possible. Other path expressions and execution-order dependencies require review.

## Required actions

1. Supply `STAN_Paper2_theta_Identity.stan` used for the paper.
2. Supply the actual `Data_all.RData` and `imputed_matrix.csv` **privately**
   for validation, or provide approved data access instructions.
3. Audit all remaining path concatenations and relative references.
4. Check that each script runs in a fresh R session, not relying on
   objects defined by earlier notebook chunks or saved workspace images.
5. Record exact package versions and create a `renv.lock` after a clean run.
6. Check the study AU list: one code section includes AU45; manuscript
   documentation may instead specify AU24. Confirm correct list.
7. Resolve analysis choice: source contains ELBO model selection *and*
   held-out AUC selection. Specify which corresponds to final manuscript.
8. Confirm final grid of latent dimensions and reported simulation settings.
9. Verify that folds, preprocessing, and imputation are fit on training data
   only where applicable, to prevent data leakage.
10. Check all result tables/figures against the accepted manuscript.
11. Remove any remaining identifying file paths, usernames, tokens,
    subject IDs or sensitive outputs before making repository public.
12. Determine code license, coauthor permissions, and journal data policy.

## Script inventory

- `01_simulation_study.R`: simulated training/test datasets; Bayesian VB vs FPCA logistic.
- `02_misspecification_study.R`: true vs fitted latent dimension.
- `03_main_model_tables.R`: real-data fit and model summaries.
- `04_subject_level_cv.R`: subject-stratified cross-validation.
- `05_fpca_comparators.R`: FPCA classifier comparisons.
- `06_predictive_coverage.R`: 50%, 80%, 95% predictive interval coverage.
- `07_elbo_dimension_selection.R`: latent-dimension selection and ELBO.
- `08_latent_importance.R`: AU/emotion importance scores.

## Limitations of the supplied source

The notebook includes duplicated package setup, hard-coded paths, mixed
analysis versions and manual file loading. Its embedded code cannot be
claimed to reproduce manuscript findings without the missing inputs and
execution validation.
