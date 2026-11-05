# Reproducibility and Numerical Variability

The proposed Bayesian multivariate functional model is estimated using mean-field automatic differentiation variational inference (ADVI), implemented through the rstan::vb() function.

Although a fixed random seed (seed = 125) is specified to support reproducibility, some numerical differences may arise when analyses are repeated across different computational environments. These differences result from stochastic gradient optimization, floating-point calculations, software and compiler versions, and Monte Carlo variability associated with posterior draws from the fitted variational approximation.
# Main Model Results (D = 8)

## Overview

This directory contains the main empirical results generated using the proposed Bayesian multivariate functional model for facial Action Unit (AU) trajectories. The analysis evaluates differences between children with autism spectrum disorder (ASD) and neurotypical (NT) children using 17 facial Action Units measured across four emotional expressions: Angry, Happy, Sad, and Surprised.

The empirical dataset includes 55 participants (21 ASD and 34 NT). Facial AU trajectories are represented using a shared functional basis and subject-specific latent traits. The model uses eight latent dimensions (D = 8), with diagnostic group membership modeled through logistic regression on the latent traits.

Posterior inference is performed using mean-field automatic differentiation variational inference (ADVI), implemented in Stan through the `rstan` package.

The analysis generates posterior summaries of logistic regression coefficients, predicted ASD probabilities, Gram matrix diagnostics for the latent functional basis, and classification performance measures.

## Available Results

The following CSV files are provided in `results/Main_Tables/`:

| File | Description |
|---|---|
| `Table1_Logistic_Coefficients.csv` | Posterior means, standard deviations, and 95% credible intervals for the logistic regression intercept and latent trait coefficients. |
| `Table2_Posterior_ASD_Probability_Summary.csv` | Descriptive summaries of posterior mean ASD probabilities by diagnostic group, including mean, SD, median, quartiles, minimum, and maximum. |
| `Table3_Gram_Diagnostics.csv` | Summary diagnostics assessing approximate orthonormality of the estimated latent functional basis, based on the Gram matrix. |
| `Classification_Performance.csv` | Training-sample classification performance for D = 8, including AUC, accuracy, sensitivity, specificity, and balanced accuracy. |

## Intermediate Model Files

The script also generates:

`results/Main_Tables/fit_D8.RData`

This file contains the fitted Stan model object obtained using mean-field ADVI.

**Due to its large file size, `fit_D8.RData` is not included in the public GitHub repository.** The model fit is generated automatically when the analysis script is executed and is saved locally in the output directory.

The final CSV tables are provided so users can examine the main empirical results without repeating the computationally intensive model-fitting procedure.

## Model Configuration

| Parameter | Setting |
|---|---|
| Participants | 55 (21 ASD, 34 NT) |
| Facial Action Units | 17 |
| Emotional expressions | 4 |
| Time points per trajectory | 232 |
| Latent dimensions | D = 8 |
| Inference method | Mean-field ADVI |
| Maximum iterations | 45,000 |
| Gradient samples | 2 |
| ELBO evaluation interval | 100 |
| Posterior samples | 1,000 |
| Random seed | 125 |
| Classification threshold | 0.5 |

## Classification Performance

Classification is based on posterior mean ASD probabilities obtained from the fitted model. A probability threshold of 0.5 is used to assign diagnostic group membership.

Performance is summarized using AUC, accuracy, sensitivity, specificity, and balanced accuracy.

These measures are calculated using the same participants included in model fitting and therefore represent **training-sample classification performance rather than out-of-sample predictive performance**.

Five-fold cross-validation results are documented separately in `results/Main_Tables/CV_test/`.

## Reproducibility

The analysis requires the following files:

- **R script:** `scripts/03_main_model_tables.R`
- **Stan model:** `stan/STAN_file.stan`
- **Input data:** `data/real/Data_all.RData`

Run the analysis from the repository root:

```r
source("scripts/03_main_model_tables.R")
```

The script automatically creates the directory:

`results/Main_Tables/`

and saves the fitted model object and four CSV summary tables.

## Computational Notes

The fitted Stan model is excluded from the public repository because of its large file size. Users can regenerate the fitted model and associated summary tables by executing the provided R script.

The analysis requires R and the packages `rstan`, `pROC`, `dplyr`, `tidyr`, `knitr`, and `kableExtra`.

Reproducing the model fit may require substantial computational resources. Small numerical differences may occur across software versions and computational environments.
# Cross-Validation Results (D = 8)

## Overview

This directory contains the summary results from five-fold, subject-level stratified cross-validation of the proposed Bayesian multivariate functional model with eight latent dimensions (D = 8). The analysis evaluates classification performance in distinguishing children with Autism Spectrum Disorder (ASD) from Neurotypical (NT) children using facial Action Unit (AU) trajectories.

The analysis includes 55 participants (21 ASD and 34 NT). For each fold, the model is fitted using mean-field automatic differentiation variational inference (ADVI) on the training participants, and posterior predictions are generated for held-out participants.

**Due to their large file sizes, the intermediate Stan model fits (`fit_fold_1.RData` through `fit_fold_5.RData`) and associated `.RData` prediction objects are not included in this GitHub repository.** These files are generated automatically when the cross-validation script is executed and are saved locally in `results/Main_Tables/CV_test/`.

The repository provides the R code necessary to reproduce the analysis, along with the final CSV summary table of classification performance.

## Available Results

| File | Description |
|---|---|
| `CV_Extended_Summary_Table_D8.csv` | Final summary of five-fold cross-validation performance, including AUC, accuracy, sensitivity, specificity, balanced accuracy, predicted ASD probabilities by diagnostic group, and logistic regression coefficient summaries. |

## Reproducibility

The cross-validation analysis can be reproduced using:

- **R script:** `scripts/04_fold_level_cv_test.R`
- **Stan model:** `stan/STAN_file.stan`
- **Input data:** `data/real/Data_all.RData`

Run the analysis from the repository root:

```r
source("scripts/04_fold_level_cv_test.R")
```

The script automatically generates the intermediate model fits, posterior predictions, and final summary results in:

`results/Main_Tables/CV_test/`

Although the large intermediate `.RData` files are excluded from the repository, they can be regenerated by executing the provided analysis script. Reproducing the full analysis requires fitting five Bayesian models and may be computationally intensive.


