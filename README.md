# Explainable Bayesian Latent Score Model for Functional Data with Application to Autism Spectrum Disorder Scoring

**Reproducibility materials — preparation draft; not yet validated.**

This repository organizes R analysis code for a Bayesian latent functional
model applied to dynamic facial action-unit (AU) intensity trajectories
recorded during a social-robot facial-expression task. The study compares
children with autism spectrum disorder (ASD) and neurotypical (NT) children
and examines diagnostic classification, predictive performance and
AU–emotion patterns.

> **Status:** The original Stan model is now included. The original empirical
> datasets (`Data_all.RData` and `imputed_matrix.csv`) are restricted and
> **will not be shared**. This is a code-availability release candidate, not
> a publicly reproducible empirical-results archive. The scripts have not
> been validated end-to-end.

## Contents

| Location | Description |
|---|---|
| `scripts/01_simulation_study.R` | Simulation scenarios and FPCA–logistic comparator |
| `scripts/02_misspecification_study.R` | Latent-dimension misspecification experiments |
| `scripts/03_main_model_tables.R` | Main real-data fits and summaries |
| `scripts/04_subject_level_cv.R` | Subject-level cross-validation |
| `scripts/05_fpca_comparators.R` | FPCA-based classifier comparisons |
| `scripts/06_predictive_coverage.R` | Held-out predictive interval coverage |
| `scripts/07_elbo_dimension_selection.R` | ELBO and dimension-selection analysis |
| `scripts/08_latent_importance.R` | AU–emotion latent importance |
| `R/` | Small reusable package and data checks |
| `stan/` | Supplied original Stan model |
| `data/private/` | Restricted research inputs (excluded from Git) |
| `data/example/` | Clearly labeled synthetic format examples |
| `docs/` | Dataset dictionary and reproducibility audit |
| `original/` | Original R Markdown retained for private audit only; excluded from public ZIP |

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
