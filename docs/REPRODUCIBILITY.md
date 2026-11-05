

## Script inventory

- `01_main_model_tables.R`: real-data fit and model summaries for D=8.
- `02_fold_level_cv_test.R`: fold-stratified cross-validation for D=8.
- `03_fpca_comparators.R`: FPCA classifier comparisons.
- `04_predictive_coverage.R`: 50%, 80%, 95% predictive interval coverage.
- `05_elbo_dimension_selection.R`: latent-dimension selection and ELBO.
- `06_latent_importance.R`: AU/emotion importance scores.

## Limitations of the supplied source

The proposed Bayesian multivariate functional model is estimated using mean-field automatic differentiation variational inference (ADVI), implemented through the rstan::vb() function.

Although a fixed random seed (seed = 125) is specified to support reproducibility, some numerical differences may arise when analyses are repeated across different computational environments. These differences may result from stochastic gradient optimization, floating-point calculations, software and compiler versions, and Monte Carlo variability associated with posterior draws from the fitted variational approximation.


