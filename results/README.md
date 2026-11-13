# Main Model Results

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

# Cross-Validation Results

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

This directory contains the publication-ready results from the posterior predictive coverage evaluation of a Bayesian multivariate functional model for facial Action Unit (AU) intensity trajectories in children with autism spectrum disorder (ASD) and neurotypical (NT) children.

Predictive performance was evaluated using **stratified five-fold subject-level cross-validation**, with results reported separately for the ASD and NT groups.

The model was fitted with a latent dimension of \(D=8\) using mean-field automatic differentiation variational inference (ADVI). In each cross-validation fold, model parameters were estimated using only the training participants. Predictions for held-out participants were generated without conditioning on their observed AU trajectories.

For each posterior parameter draw, new subject-specific latent traits were simulated from the hierarchical model conditional on diagnostic status. Replicated AU trajectories were then generated by incorporating latent-score and observation-level variability. Predictions were transformed back to the original AU intensity scale (0–5).

Empirical predictive coverage was evaluated using pointwise 50%, 80%, and 95% posterior predictive intervals.

## Output Files

The analysis produces two publication-ready CSV tables.

### 1. `Table1_Overall_Group_Coverage_68_Emotion_AU.csv`

This table summarizes empirical posterior predictive interval coverage separately for ASD and NT participants.

For each diagnostic group, the table reports the mean and standard deviation (SD) of empirical coverage for nominal 50%, 80%, and 95% predictive intervals.

Coverage was first calculated for each of the 68 emotion–AU combinations (4 emotions × 17 AUs), pooling observed time points across held-out participants and cross-validation folds. The overall mean and SD were then calculated across the 68 combinations within each diagnostic group.

**The reported SD represents variability across emotion–AU combinations, not variability across participants or cross-validation folds.**

The table contains:

- `Group`: Diagnostic group (ASD or NT).
- `50% PI Coverage, % (SD)`: Mean (SD) of empirical 50% interval coverage.
- `80% PI Coverage, % (SD)`: Mean (SD) of empirical 80% interval coverage.
- `95% PI Coverage, % (SD)`: Mean (SD) of empirical 95% interval coverage.

All values are expressed as percentages.

### 2. `Table2_Emotion_AU_95_Coverage.csv`

This table provides detailed empirical coverage of the nominal 95% pointwise posterior predictive intervals for each diagnostic group, emotion, and AU.

Rows correspond to the 17 facial AUs, and columns represent ASD and NT coverage across four emotions: Angry, Happy, Sad, and Surprised.

For each emotion–AU–group combination, coverage was calculated as the proportion of observed AU intensity values falling within the corresponding 95% posterior predictive interval, pooled across held-out participants and time points.

The table contains the following columns:

- `AU`
- `Angry_ASD`, `Angry_NT`
- `Happy_ASD`, `Happy_NT`
- `Sad_ASD`, `Sad_NT`
- `Surprised_ASD`, `Surprised_NT`

Coverage percentages are rounded to one decimal place.

## Statistical Procedure

The posterior predictive coverage evaluation follows these steps:

1. **Cross-validation:** Participants are partitioned into five mutually exclusive folds, stratified by diagnostic group. All trajectories belonging to a participant remain within the same fold.

2. **Model estimation:** For each fold, the Bayesian multivariate functional model is fitted using the four training folds. The remaining fold is reserved for predictive evaluation.

3. **Posterior approximation:** Posterior draws of the global model parameters are obtained using mean-field ADVI.

4. **Generation of new latent traits:** For each posterior draw, new subject-specific latent traits are sampled from the multivariate standard normal prior. A diagnostic status is generated using the logistic regression component of the hierarchical model. Simulated latent traits are retained when the generated diagnostic status matches the diagnostic group of the held-out participant.

5. **Posterior predictive simulation:** Replicated individual-level AU trajectories are generated using the sampled latent traits, emotion–AU-specific model parameters, latent-score variability, and observation-level variability.

6. **Inverse transformation:** Replicated trajectories are transformed to the original AU intensity scale (0–5).

7. **Predictive intervals:** Central 50%, 80%, and 95% pointwise posterior predictive intervals are constructed from the empirical quantiles of replicated individual-level trajectories.

8. **Coverage evaluation:** Observed AU intensities from held-out participants are compared with the corresponding group-conditional predictive intervals. The observed diagnostic status is used only to select the appropriate group-conditional predictive distribution.

9. **Results aggregation:** Coverage is pooled across held-out participants and time points for each diagnostic group, emotion, and AU. The resulting estimates are summarized in the two publication-ready tables.

**Importantly, held-out AU trajectories are not used to estimate latent traits or construct predictions.** The analysis therefore evaluates predictive performance for new individuals with known diagnostic status, rather than conditional reconstruction of observed trajectories.

## Output Management

The analysis exports only two final publication-ready CSV files:

- `Table1_Overall_Group_Coverage_68_Emotion_AU.csv`
- `Table2_Emotion_AU_95_Coverage.csv`

Intermediate posterior predictive trajectories, latent-trait simulations, subject-level coverage summaries, and fold-specific results are retained in memory during execution but are not exported as separate files.

Stan models are fitted independently for each cross-validation fold. **Fitted Stan objects are not saved to disk.** After each fold, the fitted model and associated intermediate objects are removed from memory to reduce memory usage.

Consequently, rerunning the analysis requires refitting all five models.

## Reproducibility

**Analysis script:** `scripts/04_predictive_coverage.R`

**Stan model:** `stan/STAN_file.stan`

**Input dataset:** `data/coverage/full_parsed.RData`

**Output directory:** `results/Coverage/`

### Analysis Settings

| Parameter | Specification |
|---|---|
| Cross-validation | Five-fold, stratified by diagnostic group |
| Fold assignment seed | 123 |
| Latent dimension | 8 |
| Inference method | Mean-field ADVI |
| Maximum ADVI iterations | 45,000 |
| Posterior samples per fold | 1,000 |
| Predictive simulations | Up to 1,000 posterior draws per fold |
| Predictive interval levels | 50%, 80%, 95% |
| Evaluation scale | Original AU intensity scale (0–5) |
| Diagnostic groups | ASD and NT |
| Number of emotions | 4 |
| Number of facial AUs | 17 |
| Number of emotion–AU combinations | 68 |
| Number of group–emotion–AU combinations | 136 |

### Required R Packages

- `rstan`
- `dplyr`
- `tidyr`

### Running the Analysis

From the repository root, execute:

```r
source("scripts/04_predictive_coverage.R")
```

The script requires the prepared `.RData` dataset and the Stan model specification.

The analysis automatically generates the two CSV summary tables in `results/Coverage/`.

Because the model is refitted separately for each fold, execution may be computationally intensive. Minor numerical differences may occur across software environments.

## Interpretation

Empirical posterior predictive coverage measures the proportion of observed AU intensity values contained within a specified pointwise posterior predictive interval.

For a nominal 95% predictive interval, empirical coverage near 95% indicates that the interval contains approximately 95% of observed held-out AU intensity values across the evaluated subjects and time points.

Coverage below the nominal level may indicate insufficient predictive uncertainty or model misspecification, whereas coverage above the nominal level may indicate comparatively wide predictive intervals.

The reported coverage estimates are **pointwise**, meaning that coverage is evaluated at individual time points rather than requiring an entire functional trajectory to fall within a simultaneous predictive band.

The results provide a descriptive assessment of group-conditional, new-individual predictive calibration across diagnostic groups, emotions, and facial AUs.

Because posterior uncertainty is approximated using mean-field ADVI, predictive calibration may also be affected by limitations of the variational approximation.

These analyses evaluate predictive interval calibration and do not, by themselves, establish the accuracy of individual ASD classification or the model's ability to discriminate between diagnostic groups.

# Posterior predictive ASD–NT differences in facial action-unit intensity

## Overview

This analysis uses a Bayesian multivariate functional model to compare facial action-unit (AU) intensity trajectories between children in the autism spectrum disorder (ASD) and neurotypical (NT) groups. The script fits the model from the Stan source file and generates a single heatmap summarizing model-based, posterior predictive ASD–NT differences for each emotion–AU combination.

## Inputs and execution

Run from the root of the repository:

```bash
Rscript scripts/06_Posterior_Predictive_ASD_NT_Heatmap_RData.R
```

The script expects:

- `stan/STAN_file.stan` — Stan model source.
- `data/coverage/full_parsed.RData` — an RData workspace containing an object named `full_parsed`, with fields `I`, `N`, `Y_Curves`, `AU`, `E`, `ID`, and `ASD`.

Install the R packages `rstan`, `dplyr`, and `ggplot2` before running. No `.rds` file or previously fitted Stan model is required. The script assumes it is launched from the repository root.

## Model and posterior predictive procedure

The script fits a model with **eight latent dimensions (D = 8)** using mean-field variational Bayes (45,000 iterations, requesting 1,000 output draws). It then uses up to 1,000 draws to generate replicated latent traits and trajectories for the ASD and NT groups. Replicated group sizes are set to the observed group sizes. Latent traits are sampled under the fitted logistic ASD-status model and retained according to simulated group status. Predicted trajectories are transformed back to the original **0–5 AU intensity scale**, then averaged within each replicated group at each time point.

For posterior draw \(s\), emotion \(j\), AU \(k\), and time \(t\), the group difference is

\[
\Delta_{jk}^{(s)}(t) = \overline{Y}_{\mathrm{ASD},jk}^{(s)}(t) - \overline{Y}_{\mathrm{NT},jk}^{(s)}(t).
\]

The script averages each draw's difference across time and summarizes these draw-level averages to obtain the heatmap estimate and its 95% interval.

## Results: interpreting the heatmap

**Output file:** `results/Coverage/Posterior_predictive_ASD_NT_difference_heatmap.png`

The heatmap contains **68 cells** (17 AUs × 4 emotions: Angry, Happy, Sad, and Surprised). Each cell reports the estimated **time-averaged posterior predictive difference in AU intensity (ASD minus NT)**, rounded to two decimal places.

- **Positive values (red):** The model predicts higher average AU intensity in the ASD group than in the NT group for that AU and emotion.
- **Negative values (blue):** The model predicts lower average AU intensity in the ASD group than in the NT group.
- **Values near zero (white):** The predicted group-average intensities are similar after averaging over time.
- **Asterisk (`*`):** The central 95% posterior predictive interval for the **time-averaged signed difference** excludes zero. A cell without an asterisk has an interval that includes zero.

Color indicates the **direction and magnitude of the signed difference**, not the absolute magnitude of group separation. Because differences are averaged over time, opposing positive and negative differences at different time points can cancel. The heatmap therefore does not describe the entire time-varying trajectory or identify the time points at which differences arise.

### Interpretation and limitations

The heatmap is a **model-based posterior predictive comparison** of simulated group-mean trajectories, incorporating variation in posterior parameter draws and newly simulated subjects/trajectories. The intervals shown by asterisks are **posterior predictive intervals**, not frequentist confidence intervals or multiplicity-adjusted hypothesis tests. An asterisk should not be described as a multiplicity-adjusted statistically significant result. The heatmap does not establish an AU as an ASD diagnostic marker and does not measure out-of-sample classification accuracy.

**No numerical findings are asserted in this README:** the actual cell estimates and marked AU–emotion combinations must be read from the PNG after the Stan model and posterior predictive simulation are run. In particular, this README does not claim that any specific AU or emotion exhibits a larger ASD–NT difference.

## Saved outputs and reproducibility

Only the heatmap PNG is saved by this script. The fitted Stan object, posterior draws, and participant-level data are held in memory and are not written to the repository. The script uses a fixed random seed (`123`); results can still depend on the Stan/R environment and numerical implementation. Model fitting and heatmap generation have **not been executed or numerically verified** in the present environment.

To publish the result, run the script locally, inspect the heatmap, and commit/push `results/Coverage/Posterior_predictive_ASD_NT_difference_heatmap.png` to the repository.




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
