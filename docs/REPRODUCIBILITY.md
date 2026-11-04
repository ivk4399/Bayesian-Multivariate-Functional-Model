

## Script inventory

- `01_simulation_study.R`: true D=3 vs fitted D=1,3,5 latent dimension.
- `02_misspecification_study.R`: true D=3 vs fitted D=1,3,5 latent dimension.
- `03_main_model_tables.R`: real-data fit and model summaries for D=8.
- `04_fold_level_cv_test.R`: fold-stratified cross-validation for D=8.
- `05_fpca_comparators.R`: FPCA classifier comparisons.
- `06_predictive_coverage.R`: 50%, 80%, 95% predictive interval coverage.
- `07_elbo_dimension_selection.R`: latent-dimension selection and ELBO.
- `08_latent_importance.R`: AU/emotion importance scores.

## Limitations of the supplied source

The proposed Bayesian multivariate functional model is estimated using mean-field automatic differentiation variational inference (ADVI), implemented through the rstan::vb() function.

Although a fixed random seed (seed = 125) is specified to support reproducibility, some numerical differences may arise when analyses are repeated across different computational environments. These differences may result from stochastic gradient optimization, floating-point calculations, software and compiler versions, and Monte Carlo variability associated with posterior draws from the fitted variational approximation.


