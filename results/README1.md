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
