
## Code availability
The Stan model and R code implementing the Bayesian multivariate functional model, simulation studies, and empirical analyses are available at [https://github.com/ivk4399/Bayesian-Multivariate-Functional-Model]. 

## Data availability
The de-identified transformed individual-level data analyzed in this study are publicly available. The original empirical datasets are not included in the public code repository due to participant confidentiality and applicable data-sharing restrictions.

# Input Data Documentation

## Overview

The `data/` directory contains the input datasets used in the Bayesian multivariate functional modeling framework for analyzing dynamic facial Action Unit (AU) intensity trajectories.

The study examines facial expression patterns in children with Autism Spectrum Disorder (ASD) and neurotypical (NT) children during interactions with the Milo humanoid robot.

Facial movements were quantified using OpenFace, which extracts intensity trajectories for 17 facial Action Units. The analysis considers four emotions: Angry, Happy, Sad, and Surprised.

The datasets support Bayesian model estimation, subject-level cross-validation, latent dimension selection, posterior predictive coverage evaluation, latent importance analysis, and comparisons with functional principal component analysis (FPCA).

## Directory Structure

The input data are organized into three subdirectories:

```text
data/
├── real/
│   ├── Data_all.RData
│   ├── imputed_matrix.csv
│   
├── elbow/
│   ├── full_parsed.RData
│   └── folds.RData
│
└── coverage/
    ├── full_parsed.RData
 
```

## 1. `data/real/` — Real-Data Analysis

This directory contains the empirical input datasets used for fitting the Bayesian multivariate functional model and implementing the FPCA-based comparison methods.

### `Data_all.RData`

This file contains the transformed facial AU trajectory data used in the main Bayesian model and subject-level cross-validation analyses.

The analysis scripts load this dataset and organize the observations by participant, emotion, Action Unit, and time point.

The data are subsequently converted into the structure required by the Stan model.

**Used for:**
- Main Bayesian multivariate functional model estimation
- Posterior parameter summaries
- Subject-level cross-validation
- ASD classification analyses

**Associated scripts:**
- `scripts/03_main_model_tables.R`
- `scripts/04_fold_level_cv_test.R`

### `full_parsed.RData`

This file contains a prepared representation of the facial AU data for Bayesian model fitting.

The `full_parsed` object organizes the functional observations and their corresponding participant, emotion, and AU indices into a structure suitable for Stan.

Its expected components include:

| Variable | Description |
|---|---|
| `I` | Number of participants |
| `N` | Total number of functional trajectories |
| `AU` | Action Unit index for each trajectory |
| `E` | Emotion index for each trajectory |
| `ID` | Participant index for each trajectory |
| `Y_Curves` | Matrix of AU intensity trajectories, organized as time points × trajectories |
| `ASD` | Binary diagnostic group indicator for each participant |

The prepared object provides a consistent representation of the functional data across analyses.

### `imputed_matrix.csv`

This file contains the facial AU data used in the FPCA-based comparison analysis.

The FPCA approach provides an alternative representation of the functional trajectories using principal component scores, which can subsequently be incorporated into classification models.

**Used for:**
- Functional principal component analysis
- FPCA-based logistic regression classification
- Comparison with the proposed Bayesian multivariate functional model

**Associated script:**
- `scripts/03_fpca_cv_test.R`

## 2. `data/elbow/` — Latent Dimension Selection

This directory contains the prepared input data and predefined cross-validation folds used for evaluating alternative latent dimensions.

### `full_parsed.RData`

This file contains the `full_parsed` object used for fitting the Bayesian model under different latent dimensions.

For each candidate dimension, the model is fitted using mean-field automatic differentiation variational inference (ADVI).

The evidence lower bound (ELBO) is calculated to compare the candidate model configurations.

The same prepared dataset is also used to fit the final D=8 model for latent importance analysis.

**Used for:**
- ELBO-based latent dimension selection
- Supplementary held-out ASD classification evaluation
- Latent importance analysis for dimensions 3, 6, 7, and 8 within the fitted (D=8) model

**Associated scripts:**
- `scripts/05_elbo_dimension_selection.R`
- `scripts/06_latent_importance.R`

### `folds.RData`

This file contains the predefined participant-level cross-validation folds used in the latent dimension selection analysis.

The object `folds` defines the partition of participants into training and held-out groups.

The same fixed split is used across candidate dimensions to ensure that differences in model performance are not caused by changes in the training sample.

The ELBO is evaluated using the training data, while classification metrics are calculated using the held-out participants.

**Associated script:**
- `scripts/05_elbo_dimension_selection.R`

## 3. `data/coverage/` — Posterior Predictive Coverage

This directory contains the prepared datasets used to evaluate posterior predictive interval coverage for facial AU intensity trajectories.

### `full_parsed.RData`

This file contains the prepared `full_parsed` object for the posterior predictive coverage analysis.

The data are used to fit the Bayesian model and evaluate the extent to which observed held-out AU trajectories fall within posterior predictive intervals.

Coverage is assessed separately for ASD and NT participants across the four emotions and 17 Action Units.

The analysis evaluates nominal predictive interval levels of 50%, 80%, and 95%.

The corresponding `.RData` file can be loaded using:

```r
load("data/coverage/full_parsed.RData")
```

**Used for:**
- Posterior predictive interval construction
- Coverage evaluation across nominal interval levels
- ASD- and NT-specific coverage summaries
- Emotion–AU-specific predictive coverage assessment

**Associated script:**
- `scripts/04_predictive_coverage.R`

## Facial Action Units and Emotion Categories

The analysis scripts use the following 17 AU labels:

`AU01`, `AU02`, `AU04`, `AU05`, `AU06`, `AU07`, `AU09`, `AU10`, `AU12`, `AU14`, `AU15`, `AU17`, `AU20`, `AU23`, `AU25`, `AU26`, and `AU45`.

The four emotion categories are:

1. Angry
2. Happy
3. Sad
4. Surprised

Together, these define 68 emotion–AU combinations.

The numerical encoding of emotions and AUs in the prepared data must match the order expected by the corresponding analysis scripts.


## Data Files and Analysis Outputs

| Input directory | Primary analysis | Output directory |
|---|---|---|
| `data/real/` | Main Bayesian model and cross-validation | `results/` |
| `data/real/` | FPCA comparison | `results/` |
| `data/elbow/` | ELBO-based dimension selection | `results/elbow/` |
| `data/elbow/` | Latent importance analysis | `results/importance/` |
| `data/coverage/` | Posterior predictive coverage | `results/coverage/` |

## Data Availability and Reproducibility

The original empirical datasets contain research data derived from observations of child participants and may be subject to institutional data-sharing restrictions.

The repository is designed to provide analysis scripts, Stan model specifications, and reproducibility documentation.

Large fitted Stan objects are not treated as input datasets and are not required to be stored in the `data/` directory. Where supported by the scripts, these model fits are regenerated directly from the prepared input data.

The analyses should be executed from the repository root so that relative input paths resolve correctly.


