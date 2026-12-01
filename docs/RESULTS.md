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

- **R script:** `scripts/01_main_model_tables.R`
- **Stan model:** `stan/STAN_file.stan`
- **Input data:** `data/real/Data_all.RData`

Run the analysis from the repository root:

```r
source("scripts/01_main_model_tables.R")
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
| `CV_Extended_Summary_Table.csv` | Final summary of five-fold cross-validation performance, including AUC, accuracy, sensitivity, specificity, balanced accuracy, predicted ASD probabilities by diagnostic group, and logistic regression coefficient summaries. |

## Reproducibility

The cross-validation analysis can be reproduced using:

- **R script:** `scripts/02_fold_level_cv_test.R`
- **Stan model:** `stan/STAN_file.stan`
- **Input data:** `data/real/Data_all.RData`

Run the analysis from the repository root:

```r
source("scripts/02_fold_level_cv_test.R")
```

The script automatically generates the intermediate model fits, posterior predictions, and final summary results in:

`results/Main_Tables/CV_test/`

Although the large intermediate `.RData` files are excluded from the repository, they can be regenerated by executing the provided analysis script. Reproducing the full analysis requires fitting five Bayesian models and may be computationally intensive. Small numerical differences may occur across software versions and computational environments.


# FPCA-Based Classification: Five-Fold Cross-Validation Results

## Overview

This directory contains the classification results from a functional principal component analysis (FPCA)-based comparison of five machine learning methods for distinguishing children with autism spectrum disorder (ASD) from neurotypical (NT) children using facial Action Unit (AU) trajectory data.

The analysis serves as a benchmark for evaluating the classification performance of the proposed Bayesian multivariate functional model.

Five competing classification methods are evaluated:

1. LASSO logistic regression
2. Ridge logistic regression
3. Elastic net logistic regression
4. Support vector machine (SVM) with a radial kernel
5. Random forest (500 trees)

The analysis uses a single stratified five-fold cross-validation procedure, with participants assigned to training and testing folds. Predictor standardization is performed using training-fold means and standard deviations, which are subsequently applied to the corresponding test fold.

## Available Results

The directory contains one publication-ready CSV file:

**`FPCA_CV_publication_table_final.csv`**

This file summarizes the cross-validation performance of the five competing classification methods.

| Column | Description |
|---|---|
| Model | Classification method |
| AUC | Mean area under the ROC curve across five folds (SD) |
| Accuracy | Mean classification accuracy across five folds (SD) |
| Sensitivity | Mean true-positive rate for ASD classification across five folds (SD) |
| Specificity | Mean true-negative rate for NT classification across five folds (SD) |
| Balanced_Accuracy | Mean of sensitivity and specificity across five folds (SD) |
| Mean ASD Probability (NT) | Mean predicted ASD probability among NT participants (SD) |
| Mean ASD Probability (ASD) | Mean predicted ASD probability among ASD participants (SD) |

Classification metrics are computed using a probability threshold of 0.5. The reported standard deviations for classification metrics describe variability across the five held-out folds. For predicted ASD probabilities, standard deviations describe variability across participants within each diagnostic group.

## Cross-Validation Procedure

Participants are assigned to five stratified folds using a fixed random seed of 123 to preserve the representation of ASD and NT participants across folds.

For each fold, the classifiers are fitted using the training participants, and ASD probabilities are predicted for the held-out participants. The LASSO, ridge, and elastic net models use internal cross-validation to select the regularization parameter.

Classification metrics are calculated separately for each held-out fold and summarized as mean (SD) across the five folds.

The final publication table also includes diagnostic-group summaries of the out-of-sample predicted ASD probabilities.

## Reproducibility

The results are generated using:

**Analysis script:** `scripts/03_fpca_cv.R`

**Input dataset:** `data/real/imputed_matrix.csv`

The input dataset contains participant identifiers, diagnostic group indicators, and precomputed FPCA-based predictors.

Run the script from the repository root:

```r
source("scripts/05_fpca_cv.R")
```

The script automatically creates the output directory:

`results/Main_Tables/FPCA_cv_test/`

and saves the final publication table as:

`FPCA_CV_publication_table_final.csv`

The analysis requires the R packages `glmnet`, `e1071`, `randomForest`, `pROC`, `dplyr`, and `tidyr`.

## Interpretation and Comparison

The FPCA-based classifiers provide conventional machine learning benchmarks for evaluating the predictive performance of the proposed Bayesian multivariate functional model.

Results from these methods can be compared with the Bayesian model's five-fold cross-validation results reported in:

`results/Main_Tables/CV_test/`

Both analyses use stratified five-fold cross-validation. However, direct paired comparisons require verification that the same participants are assigned to corresponding folds and that FPCA feature extraction and imputation do not use information from held-out participants.

The reported performance estimates should be interpreted as cross-validated classification results rather than independent external validation.

## Computational Notes

The script generates only the final publication-ready CSV table. Intermediate predictions and fold-specific performance metrics are calculated during execution but are not exported as separate files.

Small numerical differences may arise across computational environments because of stochastic model fitting and software-version differences.

# Posterior Predictive Coverage Results

## Overview

This directory contains the final publication-ready results from the posterior predictive coverage evaluation of the Bayesian multivariate functional model for facial Action Unit (AU) intensity trajectories.

The analysis evaluates the model's ability to reproduce observed AU trajectories for children with autism spectrum disorder (ASD) and neurotypical (NT) children using stratified five-fold subject-level cross-validation.

The model uses a latent dimension of \(D=8\) and mean-field automatic differentiation variational inference (ADVI). For each fold, model parameters are estimated using the training participants, while latent traits for held-out participants are estimated conditional on their observed AU trajectories.

Posterior predictive trajectories are generated by incorporating uncertainty in the latent traits, latent scores, and observation process. Empirical coverage is evaluated using pointwise 50%, 80%, and 95% posterior predictive intervals on the original AU intensity scale.

## Output Files

The analysis produces exactly two CSV tables:

### 1. `Table1_Overall_Group_Coverage_68_Emotion_AU.csv`

This table summarizes posterior predictive interval coverage separately for ASD and NT participants.

For each diagnostic group, it reports the mean and standard deviation (SD) of empirical coverage at the 50%, 80%, and 95% nominal predictive interval levels.

Coverage is first calculated for each of the 68 emotion–AU combinations (4 emotions × 17 AUs), pooling the covered time points across held-out participants. The overall mean and SD are then calculated across these 68 combinations.

The reported SD therefore represents variability across emotion–AU combinations, **not variability across individual participants or cross-validation folds**.

The table contains:

- `Group`: Diagnostic group (ASD or NT).
- `50% PI Coverage, % (SD)`: Mean and SD of empirical coverage for the nominal 50% predictive interval.
- `80% PI Coverage, % (SD)`: Mean and SD of empirical coverage for the nominal 80% predictive interval.
- `95% PI Coverage, % (SD)`: Mean and SD of empirical coverage for the nominal 95% predictive interval.

All coverage values are expressed as percentages.

### 2. `Table2_Emotion_AU_95_Coverage.csv`

This table provides detailed empirical coverage of the nominal 95% pointwise posterior predictive intervals for each AU, emotion, and diagnostic group.

Rows correspond to the 17 facial AUs, while columns report coverage for ASD and NT participants across four emotions: Angry, Happy, Sad, and Surprised.

For each emotion–AU–group combination, coverage is calculated as the proportion of observed time points falling within the corresponding 95% posterior predictive interval, pooled across held-out participants.

The table contains the following columns:

- `AU`
- `Angry_ASD`, `Angry_NT`
- `Happy_ASD`, `Happy_NT`
- `Sad_ASD`, `Sad_NT`
- `Surprised_ASD`, `Surprised_NT`

Coverage is expressed as a percentage rounded to one decimal place.

## Statistical Procedure

The posterior predictive coverage evaluation follows these steps:

1. Participants are divided into five stratified folds according to diagnostic group.
2. The Bayesian multivariate functional model is fitted using four folds, with the remaining fold held out.
3. Posterior samples of the model parameters are obtained using mean-field ADVI.
4. Latent subject-specific traits are estimated for held-out participants conditional on their observed AU trajectories.
5. Posterior predictive trajectories are generated, incorporating latent-score and observation-level variability.
6. Central 50%, 80%, and 95% pointwise posterior predictive intervals are constructed.
7. Empirical coverage is calculated by comparing observed AU intensities with the corresponding predictive intervals.
8. Coverage is aggregated by diagnostic group, emotion, and AU to generate the two final tables.

Because held-out participants' observed trajectories are used to estimate their latent traits, this analysis evaluates **conditional posterior predictive coverage**, rather than prediction of entirely unobserved trajectories.

## Output Management

**The script generates only the two final publication-ready CSV tables. Intermediate predictions, subject-level coverage summaries, and fold-specific coverage metrics are calculated during execution but are not exported as separate files.**

Intermediate Stan model fits are stored in a temporary working directory and automatically removed after execution because their large file sizes make them unsuitable for inclusion in the GitHub repository. Only the final publication-ready CSV tables are retained.

## Reproducibility

**Analysis script:** `scripts/04_predictive_coverage.R`

**Stan model:** `stan/STAN_file.stan`

**Input dataset:** `data/coverage/full_parsed.RData`

**Output directory:** `results/Coverage/`

The analysis uses the following settings:

| Parameter | Specification |
|---|---|
| Cross-validation | Five-fold, stratified by diagnostic group |
| Fold assignment seed | 123 |
| Latent dimension | 8 |
| Inference method | Mean-field ADVI |
| Maximum ADVI iterations | 45,000 |
| Posterior samples per fold | 1,000 |
| Predictive interval levels | 50%, 80%, 95% |
| Evaluation scale | Original AU intensity scale (0–5) |
| Diagnostic groups | ASD and NT |

Run the script from the repository root using:

```r
source("scripts/04_predictive_coverage.R")
```

The script requires the R packages `rstan`, `dplyr`, and `tidyr`, together with the prepared dataset and Stan model specification.

## Interpretation

Empirical coverage measures the proportion of observed AU intensity values contained within a specified posterior predictive interval.

Coverage close to the nominal level indicates agreement between the predictive interval and the observed trajectories at that interval level. Coverage below the nominal level suggests that the predictive intervals may be too narrow or that the model does not fully capture the observed variability. Coverage above the nominal level may indicate comparatively wide predictive intervals.

These results provide a descriptive assessment of the Bayesian multivariate functional model's conditional predictive performance across diagnostic groups, emotions, and facial AUs.

# Latent Dimension Selection Results
# 05_elbo_dimension_selection.R — Latent Dimension Selection (Table S2)

## Purpose

This script selects the number of latent dimensions *D* for the Bayesian multivariate functional model. It compares the candidate dimensions *D* ∈ {3, 5, 8, 10, 12} on a single, fixed, subject-level split of the data:

- **Training set:** all participants except those in fold 1 (43 children: 27 NT, 16 ASD).
- **Held-out set:** the participants in fold 1 (12 children: 7 NT, 5 ASD).

The same Stan model is fitted to the same training participants for every candidate *D*. For each *D*, the script reports:

1. **Model fit:** the evidence lower bound (ELBO) from the variational fit.
2. **Within-sample classification** of the training participants (`Train_*` columns). These are the values reported in Table S2 of the manuscript.
3. **Out-of-sample classification** of the held-out fold 1 participants (`Heldout_*` columns). These are supplementary and are not used to select *D*.

## Inputs

All paths are relative to the repository root.

| File | Object | Description |
|---|---|---|
| `stan/STAN_file.stan` | — | Stan model specification |
| `data/elbow/full_parsed.RData` | `full_parsed` | Stan-ready data: curves (`Y_Curves`), AU, emotion and subject indices, and ASD labels for all 55 children |
| `data/elbow/folds.RData` | `folds` | List of subject-level cross-validation folds; `folds[[1]]` is held out |
| `data/real/Data_all.RData` | — | Original transformed AU data (optional; not loaded by this script) |

## Output

A single file: `results/elbow/D_selection_summary.csv`, with one row per candidate *D*.

| Column | Description |
|---|---|
| `D` | Latent dimension |
| `ELBO_last` | ELBO at the final logged iteration |
| `ELBO_tail_mean` | Mean of the final five logged ELBO values (reported in Table S2) |
| `ELBO_tail_sd` | Standard deviation of the final five logged ELBO values |
| `ELBO_max` | Largest logged ELBO value |
| `ELBO_n` | Number of logged ELBO evaluations |
| `n_train`, `n_heldout` | Number of training and held-out participants |
| `Train_AUC`, `Train_Accuracy`, `Train_Sensitivity`, `Train_Specificity`, `Train_Balanced_Accuracy` | Within-sample classification metrics for the training participants |
| `Heldout_AUC`, `Heldout_Accuracy`, `Heldout_Sensitivity`, `Heldout_Specificity`, `Heldout_Balanced_Accuracy` | Out-of-sample classification metrics for the held-out participants |

Stan fits, console logs, posterior draw files and per-subject predictions are kept in memory or in a temporary folder that is deleted when the script finishes. Only the summary CSV is saved.

## Methods

**Variational fit.** For each *D*, the model is fitted to the training participants with mean-field automatic differentiation variational inference (ADVI) via `rstan::vb()`:

| Setting | Value |
|---|---|
| Maximum iterations | 45,000 (the algorithm stops earlier when the relative change in the ELBO falls below `tol_rel_obj` = 0.01, the rstan default) |
| `grad_samples` | 4 |
| `elbo_samples` | 100 |
| `eval_elbo` | 100 |
| `output_samples` | 1,000 |
| Seed | 123 + *D* |

**ELBO summary.** The ELBO trajectory is read from the ADVI console output, and the final five logged values are averaged. A larger (less negative) ELBO indicates better fit to the training curves.

**Classification.** For each participant (training or held-out), the latent trait vector θᵢ is estimated from that participant's observed AU curves only, conditional on each posterior parameter draw (Eq. 4.2 in the manuscript; computed with the Woodbury identity). The predicted probability of ASD is then obtained from the logistic regression layer and averaged over 100 equally spaced posterior draws (out of the 1,000 available). Participants are classified as ASD when the averaged probability is ≥ 0.5. AUC is computed with `pROC`; accuracy, sensitivity, specificity and balanced accuracy are computed from the resulting confusion matrix.

For training participants, these are within-sample predictions, because their curves and labels were used to fit the model. For held-out participants, they are out-of-sample predictions.

**Selection rule.** Within-sample performance is expected to increase with *D*. The dimension is chosen where the within-sample AUC begins to level off (see Section 4.1 and Section 6.1 of the manuscript). The ELBO and the held-out metrics are reported for reference.

## How to run

1. Download or clone the repository and extract it to a regular folder (R cannot run scripts from inside a `.zip` file).
2. In R, set the working directory to the repository root, i.e. the folder that contains `data/`, `scripts/`, `stan/` and `results/`:

   ```r
   setwd("path/to/Bayesian-Multivariate-Functional-Model")
   list.files()   # should show data, results, scripts, stan, ...
   ```

3. Run the script:

   ```r
   source("scripts/05_elbo_dimension_selection.R")
   ```

## Requirements

- R (≥ 4.0)
- R packages: `rstan`, `pROC`
- A working C++ toolchain for compiling the Stan model (Rtools on Windows)

## Runtime

Each fit typically converges within a few thousand ADVI iterations. Larger *D* takes longer per iteration (a gradient evaluation takes about 0.05 s for *D* = 3 and about 0.6 s for *D* = 8 on the machine described in the manuscript). Prediction for all 55 participants adds several minutes per *D*. Expect the complete run for all five dimensions to take from under an hour to a few hours, depending on hardware.

## Notes

- The script stops with an error if any required input file is missing, if fold 1 does not contain both ASD and NT participants, or if the ELBO trajectory cannot be read from the console output.
- Variational inference is stochastic; refitting on different hardware or software versions may give slightly different numerical results.
- The main analysis (`01_main_model_tables.R`) and the five-fold cross-validation (`02_fold_level_cv_test.R`) fit the selected model with *D* = 8.








## Overview

This directory contains the final results of the latent dimension selection analysis for the Bayesian multivariate functional model of facial Action Unit (AU) intensity trajectories.

The purpose of this analysis is to evaluate alternative latent dimensions and select an appropriate number of latent factors for representing coordinated facial expression patterns across emotions and AUs.

Five candidate latent dimensions were evaluated: D=3,5,6,10,12

For each candidate dimension, the Bayesian model was fitted using mean-field automatic differentiation variational inference (ADVI). Model fit was assessed using the evidence lower bound (ELBO), with held-out classification performance calculated as a supplementary evaluation.

All candidate models were evaluated using the same fixed training and held-out subject split to ensure comparability across dimensions.

## Output File

The analysis generates exactly one final CSV file:

### `D_selection_summary.csv`

This table summarizes model fit and classification performance for each candidate latent dimension.

Each row corresponds to one value of D, with columns reporting ELBO-based model fit statistics and held-out classification metrics.

| Column | Description |
|---|---|
| `D` | Number of latent dimensions |
| `ELBO_last` | ELBO at the final recorded evaluation |
| `ELBO_tail_mean` | Mean ELBO across the final five recorded evaluations |
| `ELBO_tail_sd` | Standard deviation of the final five ELBO evaluations |
| `ELBO_max` | Maximum recorded ELBO |
| `ELBO_n` | Number of recorded ELBO evaluations |
| `AUC` | Area under the ROC curve for held-out ASD classification |
| `Accuracy` | Proportion of correctly classified held-out participants |
| `Sensitivity` | Proportion of ASD participants correctly classified |
| `Specificity` | Proportion of NT participants correctly classified |
| `Balanced_Accuracy` | Average of sensitivity and specificity |

ELBO values are reported on the log scale, while classification metrics range from 0 to 1.

## Statistical Procedure

The latent dimension selection analysis follows these steps:

1. Load the prepared multivariate functional dataset and predefined subject-level cross-validation folds.
2. Select the first predefined fold as the held-out sample and use the remaining participants for model fitting.
3. Keep the training and held-out subject assignments identical across all candidate dimensions.
4. Fit the Bayesian multivariate functional model separately for each value of \(D\) using mean-field ADVI.
5. Extract the ELBO trajectory generated during variational optimization.
6. Calculate the final ELBO, mean and standard deviation of the final five ELBO evaluations, maximum ELBO, and number of ELBO evaluations.
7. Estimate latent traits for held-out participants conditional on their observed facial AU trajectories.
8. Generate posterior ASD classification probabilities and calculate AUC, accuracy, sensitivity, specificity, and balanced accuracy.
9. Combine the results across all candidate dimensions into one summary table.

The same model structure and inference settings are used across candidate dimensions, with only the latent dimension and associated parameter dimensions changing.

## Model Selection Criterion

The primary criterion for selecting the latent dimension is the mean ELBO across the final five recorded evaluations. A larger ELBO indicates a better variational objective value, balancing model fit against the divergence between the variational approximation and the posterior distribution.

Averaging the final five evaluations reduces sensitivity to fluctuations in individual ELBO estimates near the end of optimization.

Held-out classification metrics are reported as supplementary measures. AUC is also considered as the dimension-selection criterion.

## Interpretation of Results

The ELBO statistics and AUC provide a basis for comparing the candidate latent dimensions under the specified variational inference procedure.

- **ELBO_tail_mean:** The primary comparison statistic. Higher values are preferred.
- **ELBO_tail_sd:** Describes variability among the final recorded ELBO evaluations. Smaller values suggest greater stability of the recorded objective values, although they do not independently establish convergence.
- **ELBO_last:** The final recorded ELBO estimate.
- **ELBO_max:** The largest recorded ELBO estimate during optimization.
- **AUC:** Measures the ability of the model to distinguish ASD from NT participants using posterior classification probabilities.
- **Accuracy, sensitivity, and specificity:** Describe classification performance at the prespecified probability threshold of 0.5.
- **Balanced accuracy:** Summarizes classification performance while giving equal weight to ASD and NT classification rates.

Because the held-out participants' observed AU trajectories are used to estimate their latent traits, the classification metrics represent performance conditional on those observed trajectories.

The results are based on one fixed subject-level split rather than an average across all five cross-validation folds. Consequently, the classification metrics may be sensitive to the particular held-out participants.

The numerical results in `D_selection_summary.csv` should be consulted to identify the dimension with the highest final mean ELBO. The analysis procedure alone does not establish which dimension is optimal.

## Output Management

**The script generates only the final publication-ready CSV table, `D_selection_summary.csv`. Intermediate ELBO trajectories, posterior draws, subject-level predictions, and classification calculations are processed during execution but are not exported as separate files.**

Intermediate Stan model fits are not retained because their large file sizes make them unsuitable for inclusion in the GitHub repository. 

## Reproducibility

**Analysis script:** `scripts/05_elbo_dimension.R`

**Stan model:** `stan/STAN_file.stan`

**Input files:**
- `data/elbow/full_parsed.RData`
- `data/elbow/folds.RData`

**Related data directory:** `data/real/`

**Output directory:** `results/elbow/`

The analysis uses the following settings:

| Parameter | Specification |
|---|---|
| Candidate dimensions | 3, 5, 8, 10, 12 |
| Validation design | One fixed subject-level training/held-out split |
| Held-out sample | First predefined fold |
| Inference method | Mean-field ADVI |
| Maximum ADVI iterations | 45,000 |
| Gradient samples | 4 |
| ELBO samples | 100 |
| ELBO evaluation frequency | Every 100 iterations |
| Posterior samples per model | 1,000 |
| Posterior draws for classification | Up to 100 |
| ELBO summary window | Final 5 recorded evaluations |
| Classification threshold | 0.5 |
| Random seed | 123 (dimension-specific fitting seeds) |

Run the analysis from the repository root:

```r
source("scripts/05_elbo_dimension.R")
```

The script requires the R packages `rstan` and `pROC`, the input data, and the Stan model specification.

## Notes

This analysis provides an ELBO-based comparison of alternative latent dimensions under a fixed training sample. It is distinct from the separate five-fold classification cross-validation and posterior predictive coverage analyses.

The final summary table is intended to document the latent dimension selection procedure and support reporting of the selected model configuration in the manuscript.

# Latent Dimension Importance Analysis

## Overview


The analysis investigates which emotion–AU combinations contribute most strongly to selected latent dimensions associated with the classification of children with autism spectrum disorder (ASD) and neurotypical (NT) children.

The fitted model contains eight latent dimensions D=8. Four dimensions, d={3,6,7,8}, were selected for interpretation based on the posterior summaries of their corresponding logistic regression coefficients.

For each selected dimension, the analysis quantifies the magnitude of its association with each emotion–AU combination using posterior samples of the AU- and emotion-specific regression matrices.

The results provide an interpretable summary of how the latent structure of the model relates to facial expression patterns across the four emotions: Angry, Happy, Sad, and Surprised.

## Output Files

The analysis generates two final files in `results/importance/`.

### 1. `B_Importance_Top5_Formatted_D3_D6_D7_D8.csv`

This table presents the five highest-ranked emotion–AU combinations for each selected latent dimension.

Each row corresponds to one emotion–AU combination within a particular latent dimension. Rankings are based on posterior mean importance.

| Column | Description |
|---|---|
| `Latent_Dimension` | Selected latent dimension (3, 6, 7, 8) |
| `Rank` | Importance ranking within the latent dimension |
| `Emotion` | Facial emotion category |
| `AU` | Facial Action Unit identifier |
| `Importance` | Posterior mean importance score |
| `SD` | Posterior standard deviation of the importance score |
| `CrI_95` | Posterior mean and 95% credible interval |
| `Dominant_Row` | Row of the regression matrix with the largest posterior mean absolute loading |
| `Dominant_Loading` | Signed posterior mean loading for the dominant row |

The output contains 20 rows: five emotion–AU combinations for each of the four selected latent dimensions.

Higher importance scores indicate stronger loading magnitudes for the corresponding emotion–AU combination within that latent dimension.

### 2. `B_Importance_Heatmap_D3_D6_D7_D8.png`

The heatmap visualizes posterior mean importance across all 68 emotion–AU combinations for each selected latent dimension.

The figure consists of four panels corresponding to latent dimensions 3, 6, 7, and 8.

Within each panel:

- The horizontal axis represents the four emotions.
- The vertical axis represents the 17 facial Action Units.
- Tile color represents posterior mean importance.
- Higher importance values correspond to greater loading magnitudes.

Unlike the top-five table, the heatmap includes all emotion–AU combinations, allowing the distribution of importance to be examined across the complete set of facial measurements.


### Posterior uncertainty

Importance is calculated separately for each posterior draw.

Posterior standard deviations and 95% credible intervals are calculated from the distribution of draw-specific importance scores.

This approach preserves uncertainty in the regression matrices under the variational posterior approximation rather than calculating importance solely from posterior mean coefficients.

### Ranking procedure

For each selected latent dimension, all 68 emotion–AU combinations are ranked in descending order of posterior mean importance.

The five combinations with the highest scores are retained in the formatted summary table.

The heatmap uses the complete set of importance scores rather than only the top-ranked combinations.

## Interpretation of Results

The importance analysis identifies emotion–AU combinations whose latent score patterns are most strongly associated with particular participant-level latent traits.

A high importance score indicates that changes in the corresponding latent trait produce relatively large changes in the emotion–AU-specific latent score vector through the regression matrix B.

Because importance is based on squared loadings, the scores do not indicate whether an AU increases or decreases with the latent trait.

The `Dominant_Row` and `Dominant_Loading` columns provide additional information about the largest component of the corresponding regression-matrix column. However, the overall importance score reflects contributions from all matrix rows, not only the dominant component.

The importance scores describe the model's latent loading structure and should not be interpreted as direct measures of AU intensity, causal effects, or independent evidence of statistically significant ASD–NT group differences.

Furthermore, the importance scores are not classification coefficients. Their relevance to ASD classification is established through the separate logistic regression linking participant-level latent traits to diagnostic group.

### Interpretation of the heatmap

The heatmap facilitates comparisons across emotions, AUs, and selected latent dimensions.

Concentrated regions of high importance indicate emotion–AU combinations that are particularly strongly represented by a given latent trait.

Differences in the spatial patterns of importance across the four panels may suggest that the selected latent dimensions capture distinct aspects of facial expression variability.

These patterns can help identify potentially informative facial movement features for further investigation.

## Reproducibility

**Analysis script:** `scripts/06_latent_importance.R`

**Stan model:** `stan/STAN_file.stan`

**Input dataset:** `data/elbow/full_parsed.RData`

**Output directory:** `results/importance/`

The script fits the Bayesian multivariate functional model with D=8, extracts posterior samples of the emotion–AU-specific regression matrices, calculates importance scores, and generates the formatted summary table and heatmap.

Run the analysis from the repository root:

```r
source("scripts/06_latent_importance.R")
```

### Storage considerations

The fitted Stan model is not included in the GitHub repository because of its large file size.

Instead, the analysis script reconstructs the D=8 model fit from the prepared dataset and Stan model specification.

The posterior draws and intermediate importance calculations are processed in memory and are not exported as separate files.

## Notes

This analysis interprets four selected latent traits within a single D=8 model. The dimension labels 3, 6, 7, and 8 do not refer to four independently fitted models.

The importance analysis is complementary to the latent dimension selection, ASD classification, and posterior predictive coverage analyses.

Together, these analyses evaluate model complexity, classification performance, predictive adequacy, and interpretability of the latent functional representation.
