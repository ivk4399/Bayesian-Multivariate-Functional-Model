# Explainable Bayesian Latent Score Model for Functional Data with Application to Autism Spectrum Disorder Scoring


This repository organizes R analysis code for a Bayesian latent functional
model applied to dynamic facial action-unit (AU) intensity trajectories
recorded during a social-robot facial-expression task. The study compares
children with autism spectrum disorder (ASD) and neurotypical (NT) children
and examines diagnostic classification, predictive performance and
AU–emotion patterns.


## Contents

| Location | Description |
|---|---|
| `scripts/01_main_model_tables.R` | Main real-data fits and summaries |
| `scripts/02_subject_level_cv_test.R` | Subject-level cross-validation |
| `scripts/03_fpca_cv_test.R` | FPCA-based classifier comparisons |
| `scripts/04_predictive_coverage.R` | Held-out predictive interval coverage |
| `scripts/05_elbo_dimension_selection.R` | ELBO and dimension-selection analysis |
| `scripts/06_latent_importance.R` | AU–emotion latent importance |
| `stan/` | Supplied original Stan model |
| `data/coverage/` | Contains prepared facial Action Unit (AU) trajectory datasets used to evaluate posterior predictive interval coverage for ASD and NT participants across emotions and AUs |
| `data/elbow/` | Contains prepared functional datasets and predefined subject-level cross-validation folds used for ELBO-based latent dimension selection and latent importance analysis |
| `data/real/` | Contains transformed and preprocessed facial AU trajectory datasets used for the main Bayesian model, subject-level cross-validation, and FPCA-based classification comparisons |

| `docs/` | Datasets and Results and dictionaries and reproducibility|
| `results/` | results files |
| `results/Coverage/` | Posterior predictive coverage summaries by diagnostic group and emotion–AU combination. |
| `results/Main_Tables/` | Contains tables and posterior summaries from the main Bayesian multivariate functional model, including model parameter estimates, uncertainty intervals, and results supporting ASD versus NT classification. |
| `results/elbow/` | ELBO-based latent dimension selection summary |

## Prerequisites

R, RStan and its C++ toolchain, and other R packages imported by the scripts.
The uploaded code also uses packages such as `pROC`, `splines`, `dplyr`,
`tidyr`, `ggplot2`, `lme4`, `nnet`, and others. **Exact tested versions are
not available**; record them after validating the analysis in a clean R
environment.

## Quick start

1. Download/unzip the repository and set the working directory to its root.
2. Install the required R packages and configure RStan.
3. Run `Rscript scripts/00_check_environment.R` to identify missing inputs.
4. Use the included `stan/STAN_Paper2_theta_Identity.stan` (update source paths as needed).
5. **For authorized local analysis only**, store restricted study inputs under `data/private/`; do not add them to Git.
6. Follow `docs/REPRODUCIBILITY_AUDIT.md` to resolve paths and run each
   script in sequence, checking outputs against the manuscript.

To generate **synthetic example data only**:

```sh
Rscript scripts/09_make_example_data.R
```

## Data availability and ethics

The original `Data_all.RData` and `imputed_matrix.csv` **cannot be shared** and are not included. Never upload participant-level data or derived sensitive artifacts. See `docs/RESTRICTED_DATA_POLICY.md` and `docs/DATA_DICTIONARY.md`. The generated examples are synthetic and cannot reproduce the empirical results.

## Reproducing publication results

Do not claim reproduction from this archive yet. It requires the restricted datasets within an authorized environment, resolved dependencies and a verified clean run. The original notebook is retained for provenance, but should be
removed from the public release if it contains sensitive information.

## Citation

Please cite the associated manuscript (add full bibliographic details
once finalized) and the versioned repository/DOI. See `CITATION.cff`.

## Contact and licensing

Add a project contact email and an approved open-source license before
public release. See `LICENSE_NOTE.md`.
