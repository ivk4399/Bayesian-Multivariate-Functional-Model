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
| `scripts/07_Posterior_Predictive_ASD_NT_Heatmap.R` | Heatmap of posterior predictive ASD–NT differences for each emotion–AU combination 
| `stan/` | Supplied original Stan model |
| `data/coverage/` | Contains prepared facial Action Unit (AU) trajectory datasets used to evaluate posterior predictive interval coverage for ASD and NT participants across emotions and AUs |
| `data/elbow/` | Contains prepared functional datasets and predefined subject-level cross-validation folds used for ELBO-based latent dimension selection and latent importance analysis |
| `data/real/` | Contains transformed and preprocessed facial AU trajectory datasets used for the main Bayesian model, subject-level cross-validation, and FPCA-based classification comparisons |
| `docs/` | Datasets and Results dictionaries and reproducibility notes|
| `results/Coverage/` | Posterior predictive coverage summaries by diagnostic group and emotion–AU combination and a heatmap |
| `results/Main_Tables/` | Contains tables and posterior summaries from the main Bayesian multivariate functional model, including model parameter estimates, uncertainty intervals, and results supporting ASD versus NT classification. |
| `results/elbow/` | ELBO-based latent dimension selection summary |

## Prerequisites

R, RStan and its C++ toolchain, and other R packages imported by the scripts.
The uploaded code also uses packages such as `pROC`, `splines`, `dplyr`,
`tidyr`, `ggplot2`, `lme4`, `nnet`, and others. 

## Quick start

1. Download/unzip the repository and set the working directory to its root.
2. Install the required R packages and configure RStan. Use the included `stan/STAN_file.stan` (update source paths as needed). A working RStan installation and compatible C++ toolchain are required to compile and fit the Bayesian model.
4. Prepare the input datasets.

Place the required research datasets in their corresponding directories:

- `data/real/` — Main model, subject-level cross-validation,
  and FPCA comparison analyses.
- `data/coverage/` — Posterior predictive coverage analysis.
- `data/elbow/` — ELBO-based latent dimension selection
  and latent importance analysis.

See `data/README.md` for descriptions of the required input files.

5. Run the analyses

Execute the scripts in R or RStudio as needed:

```r
source("scripts/01_main_model_tables.R")
source("scripts/02_subject_level_cv_test.R")
source("scripts/03_fpca_cv_test.R")
source("scripts/04_predictive_coverage.R")
source("scripts/05_elbo_dimension_selection.R")
source("scripts/06_latent_importance.R")
source("scripts/07_Posterior_Predictive_ASD_NT_Heatmap.R")
```

Each script implements a specific analysis. The scripts do not
necessarily need to be executed sequentially, provided their
required input files are available.

6. Reproducibility Notes

Some analyses require substantial computation because the Bayesian
model is fitted using Stan.

Large fitted Stan objects are not included in the repository.
Where applicable, the analysis scripts regenerate model fits
from the prepared input datasets.

The availability of the restricted datasets and a correctly
configured RStan environment is necessary for full reproduction
of the analyses.


7. Citation

Please cite the associated manuscript and the versioned repository. See `CITATION.cff`.


