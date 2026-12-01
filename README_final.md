# Classification through a Bayesian Latent Score Model for Multivariate Functional Data with Application to Autism Spectrum Disorder Scoring

R and Stan code for the manuscript by Irina Kondaurova, Jeremy T. Gaskins, Gregory Barnes and Dan O. Popa (University of Louisville).

The code fits a hierarchical Bayesian latent score model to facial action unit (AU) intensity trajectories recorded while children imitated facial expressions shown by the humanoid robot Milo. The model represents each child's AU trajectories through a low-dimensional set of latent functions and subject-level latent traits, and links the latent traits to autism spectrum disorder (ASD) status through an embedded logistic regression layer. Posterior inference uses mean-field automatic differentiation variational inference (ADVI) in Stan.

---

## Contents

1. [Study data](#study-data)
2. [Repository structure](#repository-structure)
3. [Requirements](#requirements)
4. [Quick start](#quick-start)
5. [Scripts](#scripts)
6. [Input data](#input-data)
7. [Results](#results)
8. [Computational settings](#computational-settings)
9. [Reproducibility notes](#reproducibility-notes)
10. [Citation and license](#citation-and-license)

---

## Study data

| Item | Value |
|---|---|
| Participants | 55 children aged 8–12 years: 21 with ASD and 34 neurotypical (NT) |
| Emotions | Angry, Happy, Sad, Surprised |
| Facial action units | 17 (AU01, AU02, AU04, AU05, AU06, AU07, AU09, AU10, AU12, AU14, AU15, AU17, AU20, AU23, AU25, AU26, AU45) |
| Curves per child | Up to 68 (4 emotions × 17 AUs); some curves are missing |
| Time points per curve | 232 |
| AU extraction | OpenFace; intensities on a 0–5 scale |
| Modeling scale | Logit of the unit-scaled intensity, logit((Y/5 + c)/(1 + 2c)) with c = 0.01; results are transformed back to the 0–5 scale |

The data were collected in the National Science Foundation project *Adaptive Partnership for the Robotic Treatment of Autism* (Award No. 1838808).

---

## Repository structure

```text
.
├── README.md
├── CITATION.cff
├── LICENSE_NOTE.md
├── stan/
│   └── STAN_file.stan                      Bayesian latent score model
├── scripts/
│   ├── 01_main_model_tables.R              Full-data fit (D = 8) and main tables
│   ├── 02_fold_level_cv_test.R             Five-fold cross-validation (D = 8)
│   ├── 03_fpca_cv_test.R                   FPCA-based comparison classifiers
│   ├── 04_predictive_coverage.R            Posterior predictive interval coverage
│   ├── 05_elbo_dimension.R                 Latent dimension selection (D = 3, 5, 8, 10, 12)
│   ├── 06_latent_importance.R              Emotion–AU importance for ASD-related latent traits
│   └── 07_Posterior_Predictive_ASD_NT_Heatmap.R   ASD–NT difference heatmap
├── data/
│   ├── real/        Data_all.RData, imputed_matrix.csv
│   ├── elbow/       full_parsed.RData, folds.RData
│   └── coverage/    full_parsed.RData
└── results/
    ├── Main_Tables/         Output of scripts 01, 02 (CV_test/) and 03 (FPCA_cv_test/)
    ├── Coverage/            Output of scripts 04 and 07
    ├── elbow/               Output of script 05
    └── importance/          Output of script 06
```

---

## Requirements

- **R** (version 4.0 or later)
- **RStan** with a working C++ toolchain (Rtools on Windows; Xcode command-line tools on macOS). See the [RStan installation guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started).
- **R packages:**

| Package | Used by scripts |
|---|---|
| `rstan` | 01, 02, 04, 05, 06, 07 |
| `pROC` | 01, 02, 03, 05 |
| `dplyr` | 01, 02, 03, 04, 07 |
| `tidyr` | 01, 03, 04 |
| `ggplot2` | 07 |
| `knitr`, `kableExtra` | 01, 02 |
| `glmnet`, `e1071`, `randomForest` | 03 |

Install them with:

```r
install.packages(c("rstan", "pROC", "dplyr", "tidyr", "ggplot2",
                   "knitr", "kableExtra", "glmnet", "e1071", "randomForest"))
```

---

## Quick start

1. Download the repository and **extract the ZIP file** to a regular folder. R cannot run scripts from inside a ZIP file.
2. Open R or RStudio and set the working directory to the repository root, i.e. the folder that contains `scripts/`, `stan/`, `data/` and `results/`:

   ```r
   setwd("path/to/Bayesian-Multivariate-Functional-Model")
   list.files()   # should list: data, results, scripts, stan, ...
   ```

3. Run any analysis script from the repository root, for example:

   ```r
   source("scripts/01_main_model_tables.R")
   ```

The scripts are independent: each one reads its own inputs from `data/`, compiles the Stan model if needed, and writes its outputs to `results/`. They do not have to be run in order.

---

## Scripts

The table below links each script to the manuscript tables and figures it produces.

| Script | Analysis | Input data | Output (under `results/`) | Manuscript |
|---|---|---|---|---|
| `01_main_model_tables.R` | Fits the model with D = 8 to all 55 children. Summarizes the logistic regression coefficients, posterior ASD probabilities by group, orthonormality (Gram matrix) diagnostics of the latent basis, and in-sample classification metrics. | `data/real/Data_all.RData` | `Main_Tables/Table1_Logistic_Coefficients.csv`, `Table2_Posterior_ASD_Probability_Summary.csv`, `Table3_Gram_Diagnostics.csv`, `Classification_Performance.csv`, `fit_D8.RData`* | Table 3 (Training rows), Table S3 |
| `02_fold_level_cv_test.R` | Stratified five-fold subject-level cross-validation with D = 8. For each held-out child, the latent traits are estimated from the child's observed curves only (Eq. 4.2), and the ASD probability is averaged over posterior draws. | `data/real/Data_all.RData` | `Main_Tables/CV_test/CV_Extended_Summary_Table.csv`, fold fits and predictions (`.RData`)* | Table 3 (CV-test rows) |
| `03_fpca_cv_test.R` | Two-stage comparison classifiers: precomputed functional principal component (FPC) scores are used as predictors in LASSO, ridge and elastic net logistic regression, a radial-kernel SVM and a random forest, evaluated with the same five-fold design. | `data/real/imputed_matrix.csv` | `Main_Tables/FPCA_cv_test/FPCA_CV_publication_table_final.csv` | Table 3 (CV-FPCA rows) |
| `04_predictive_coverage.R` | Pointwise 50%, 80% and 95% posterior predictive interval coverage for new children, separately for ASD and NT, using five-fold cross-validation. New latent traits are simulated for each diagnostic group; held-out curves are used only to evaluate coverage. | `data/coverage/full_parsed.RData` | `Coverage/Table1_Overall_Group_Coverage_68_Emotion_AU.csv`, `Coverage/Table2_Emotion_AU_95_Coverage.csv` | Table 4, Table S5 |
| `05_elbo_dimension.R` | Compares D = 3, 5, 8, 10 and 12 on one fixed split (fold 1 held out). Reports the ELBO and classification metrics for the training children (within sample) and for the held-out children (out of sample). | `data/elbow/full_parsed.RData`, `data/elbow/folds.RData` | `elbow/D_selection_summary.csv` | Table S2 |
| `06_latent_importance.R` | Fits the D = 8 model and ranks the five emotion–AU combinations with the largest importance S_jkd (Eq. 4.5) for the ASD-associated latent dimensions d = 3, 6, 7 and 8. | `data/elbow/full_parsed.RData` | `importance/B_Importance_Top5_Formatted_D3_D6_D7_D8.csv` | Table S4 |
| `07_Posterior_Predictive_ASD_NT_Heatmap.R` | Fits the D = 8 model, simulates new ASD and NT groups from the posterior predictive distribution, and plots the time-averaged ASD − NT difference in AU intensity for every emotion–AU combination. | `data/coverage/full_parsed.RData` | `Coverage/Posterior_predictive_ASD_NT_difference_heatmap.png` | Figure S3 |

\* Large model objects are created locally when the script runs and are **not** included in the repository.

### Details by script

**01 — Main model.** The classification metrics in `Classification_Performance.csv` are computed for the same children used to fit the model, from the posterior mean of `p_asd` (Stan generated quantities) with a 0.5 threshold. They describe in-sample fit, not predictive performance.

**02 — Cross-validation.** Folds are stratified by diagnostic group (seed = 123), so each child is held out exactly once. Metrics (AUC, accuracy, sensitivity, specificity, balanced accuracy) are computed within each fold and reported as mean (SD) across the five folds. The table also reports the mean (SD) predicted ASD probability in each diagnostic group and fold-averaged logistic coefficients.

**03 — FPCA comparison.** The FPC scores in `imputed_matrix.csv` were estimated for each emotion–AU curve with PACE (`fdapace`), retaining about 80% of the variance, and missing scores were imputed with `mice` (predictive mean matching). Because these steps used the full data set, the comparison classifiers may benefit from some information leakage between training and test folds; the Bayesian model in script 02 uses only the training data in each fold. Predictors are standardized within each fold using training-fold means and SDs.

**04 — Predictive coverage.** For each posterior draw, a new latent trait vector is drawn from its N(0, I) prior and accepted when the simulated ASD status matches the target group (rejection sampling). Replicated trajectories include latent-score and measurement noise and are transformed back to the 0–5 scale. Coverage is pooled over children and time points within each group × emotion × AU combination. In the overall table, the SD describes variation across the 68 emotion–AU combinations, not across children. Stan fits are not saved, so each run refits all five folds.

**05 — Dimension selection.** The same training children (43: 27 NT, 16 ASD) are used for every D, and the same 12 children (7 NT, 5 ASD) are held out. The ELBO is summarized as the mean of the final five logged values. Predictions average over 100 equally spaced posterior draws. Columns prefixed `Train_` are within-sample results for the training children; columns prefixed `Heldout_` are out-of-sample results for fold 1 and are supplementary. Within-sample AUC is expected to increase with D; the dimension is chosen where this increase levels off. Fits and console logs are written to a temporary folder that is deleted when the script ends.

**06 — Latent importance.** For posterior draw s, emotion j, AU k and latent dimension d, S_jkd = Σ_r B_jk[r, d]². Posterior means and 95% credible intervals are computed from the draw-level values. Dimensions 3, 6, 7 and 8 are columns of the single D = 8 model whose logistic coefficients have 95% credible intervals excluding zero (Table S3); they are not separately fitted models.

**07 — Heatmap.** Simulated group sizes match the observed groups (21 ASD, 34 NT). Each cell shows the posterior mean of the time-averaged difference (ASD − NT). Positive values (red) mean higher predicted intensity in the ASD group; negative values (blue) mean higher predicted intensity in the NT group. An asterisk marks cells whose 95% posterior predictive interval excludes zero. Because differences are averaged over time, opposite differences at different time points can cancel.

---

## Input data

### `data/real/`

| File | Contents | Used by |
|---|---|---|
| `Data_all.RData` | Transformed AU trajectories for the NT (`Y_tr_ASD0`) and ASD (`Y_tr_ASD`) groups. Each column is one curve, named `"<AU>_<Emotion> S<subject>"` (for example, `"AU01_Angry S1"`); rows are the 232 time points. | 01, 02 |
| `imputed_matrix.csv` | One row per child (55 rows): the ASD indicator followed by the imputed FPC scores for each emotion–AU curve (columns such as `Angry_01_PC1`). | 03 |

### `data/elbow/` and `data/coverage/`

| File | Contents | Used by |
|---|---|---|
| `full_parsed.RData` | Object `full_parsed`, a Stan-ready version of `Data_all.RData` (see below). | 04, 05, 06, 07 |
| `folds.RData` | Object `folds`, a list of five vectors of subject indices; `folds[[1]]` is the held-out set for dimension selection. | 05 |

Fields of `full_parsed`:

| Field | Description |
|---|---|
| `I` | Number of children (55) |
| `N` | Number of observed curves |
| `Y_Curves` | Matrix of transformed AU intensities, 232 time points × N curves |
| `AU` | AU index (1–17) of each curve |
| `E` | Emotion index (1 = Angry, 2 = Happy, 3 = Sad, 4 = Surprised) of each curve |
| `ID` | Child index (1–55) of each curve |
| `ASD` | Diagnostic status of each child (0 = NT, 1 = ASD) |

Children 1–34 are NT and children 35–55 have ASD.

---

## Results

The CSV and PNG files in `results/` are the outputs used in the manuscript, so the results can be inspected without refitting the model.

| File | Description |
|---|---|
| `Main_Tables/Table1_Logistic_Coefficients.csv` | Posterior mean, SD and 95% credible interval of α₀ and α₁, …, α₈ |
| `Main_Tables/Table2_Posterior_ASD_Probability_Summary.csv` | Posterior mean ASD probability by diagnostic group: mean, SD, median, quartiles, minimum and maximum |
| `Main_Tables/Table3_Gram_Diagnostics.csv` | Deviation of the posterior mean Gram matrix F⋆ᵀF⋆ from the identity (diagonal and off-diagonal summaries) |
| `Main_Tables/Classification_Performance.csv` | In-sample AUC, accuracy, sensitivity, specificity and balanced accuracy (D = 8, threshold 0.5) |
| `Main_Tables/CV_test/CV_Extended_Summary_Table.csv` | Five-fold CV metrics, mean ASD probability by group and fold-averaged logistic coefficients, as mean (SD) |
| `Main_Tables/FPCA_cv_test/FPCA_CV_publication_table_final.csv` | Five-fold CV metrics and mean ASD probability by group for each comparison classifier (created when script 03 runs) |
| `Coverage/Table1_Overall_Group_Coverage_68_Emotion_AU.csv` | Mean (SD) coverage of the 50%, 80% and 95% predictive intervals for ASD and NT |
| `Coverage/Table2_Emotion_AU_95_Coverage.csv` | 95% interval coverage (%) by AU, emotion and group |
| `Coverage/Posterior_predictive_ASD_NT_difference_heatmap.png` | Heatmap of time-averaged ASD − NT differences in AU intensity |
| `elbow/D_selection_summary.csv` | ELBO summaries and within-sample (`Train_*`) and held-out (`Heldout_*`) classification metrics for D = 3, 5, 8, 10, 12 |
| `importance/B_Importance_Top5_Formatted_D3_D6_D7_D8.csv` | Top five emotion–AU combinations by importance for latent dimensions 3, 6, 7 and 8, with 95% credible intervals |

All classification metrics use a probability threshold of 0.5.

---

## Computational settings

All model fits use mean-field ADVI (`rstan::vb`, `algorithm = "meanfield"`) with up to 45,000 iterations and 1,000 draws from the variational approximation. ADVI stops before the iteration limit once the relative change in the ELBO falls below `tol_rel_obj` (0.01, the rstan default).

| Script | D | `grad_samples` | `eval_elbo` | Seed | Posterior draws used for prediction |
|---|---|---|---|---|---|
| 01 | 8 | 2 | 100 | 125 | 1,000 |
| 02 | 8 | 4 | 200 | 123 + fold | 1,000 |
| 04 | 8 | 4 | — | 123 | up to 1,000 |
| 05 | 3, 5, 8, 10, 12 | 4 | 100 | 123 + D | 100 |
| 06 | 8 | 2 | 100 | 125 | 1,000 |
| 07 | 8 | 4 | 200 | 123 | up to 1,000 |

Fixed model hyperparameters (passed as data to Stan): inverse-gamma IG(0.1, 0.1) priors for σ²_y and σ²_λ. Stratified folds use seed 123 in scripts 02, 03 and 04.

The analyses in the manuscript were run on a desktop computer with an Intel Core i9-13900K CPU and 64 GB RAM under Windows 11 Pro, without parallelization or GPU acceleration.

---

## Reproducibility notes

- **Run time.** Each script fits at least one Stan model; scripts 02 and 04 fit five. Time per ADVI iteration grows with D (in our runs, about 0.05 s per gradient evaluation for D = 3 and 0.6 s for D = 8). Expect each script to take from under an hour to several hours, depending on hardware.
- **Variational inference is stochastic.** Refitting on a different computer, operating system or software version can give slightly different numbers even with the same seeds.
- **Large files are not stored.** Fitted Stan objects (`fit_D8.RData`, `fit_fold_*.RData`) and per-draw predictions are created locally and are excluded from the repository because of their size.
- **Mean-field ADVI** approximates the posterior and is known to underestimate posterior uncertainty; see the Discussion in the manuscript.
- **Working directory.** All paths are relative to the repository root. If a script cannot find a file, check `getwd()` and `list.files()` first.

---

## Citation and license

If you use this code, please cite the manuscript and this repository (see `CITATION.cff`):

> Kondaurova, I., Gaskins, J. T., Barnes, G., and Popa, D. O. Classification through a Bayesian latent score model for multivariate functional data with application to autism spectrum disorder scoring. *(Under review.)*

Copyright © 2026 University of Louisville. All rights reserved. The code is made available for transparency and scientific review; no open-source license is granted. See `LICENSE_NOTE.md` for terms of use.

**Funding.** National Science Foundation grant SCH: INT: Adaptive Partnership for the Robotic Treatment of Autism (Award No. 1838808).

**Contact.** Irina Kondaurova, Department of Medicine, School of Medicine, Christina Lee Brown Envirome Institute, University of Louisville, Louisville, KY, USA — irina.kondaurova@louisville.edu
