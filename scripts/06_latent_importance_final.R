# =============================================================================
# 06_latent_importance.R
# =============================================================================
# PURPOSE
#   Produce the interpretation of the fitted D = 8 Bayesian multivariate
#   functional modelt. Identify the five highest-importance emotion–Action Unit 
#   (AU) combinations for latent-trait dimensions d = 3, 6, 7, and 8, and 
#   visualize importance for all 68 emotion–AU combinations in a four-panel 
#   heatmap.
#
# SCIENTIFIC DEFINITION
#   For posterior draw s, emotion j, AU k, and latent dimension d:
#       S[s,j,k,d] = sum_{r=1}^8 B[s,j,k,r,d]^2.
#   Posterior means, SDs, and 95% credible intervals are computed from the
#   draw-specific S values, NOT by squaring posterior mean loadings.
#   Rankings use descending posterior mean importance separately for each d.
#   These four dimensions are columns WITHIN ONE D = 8 fitted model; they are
#   not separately fitted models of dimensions 3, 6, 7, and 8.
#
# INPUTS (relative to the repository root)
#   stan/STAN_file.stan
#   data/elbow/full_parsed.RData  
#
# OUTPUTS (exactly two files; no Stan fits or posterior draws are exported)
#   results/importance/B_Importance_Top5_Formatted_D3_D6_D7_D8.csv
#   results/importance/B_Importance_Heatmap_D3_D6_D7_D8.png
#
# REPRODUCIBILITY
#   Run from the repository root:
#       source("scripts/06_latent_importance.R")
#   Requires R packages rstan and ggplot2.
#   Fitting D = 8 is computationally intensive. Stan's own
#   temporary working files may be created by the package, but the script
#   does not save fit objects, posterior draws, or intermediate tables.
#
#   ADVI configuration matches the original D=8 main-model fitting script:
#   meanfield, 45000 iterations, 2 gradient samples, ELBO evaluation every
#   100 iterations, 1000 posterior draws, seed 125.

# =============================================================================

# 1. Dependencies -------------------------------------------------------------
for (pkg in c("rstan", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing required R package: ", pkg,
         ". Install it before running this script.")
  }
}

# 2. Repository-relative paths ------------------------------------------------
stan_file <- file.path("stan", "STAN_file.stan")
data_file <- file.path("data", "elbow", "full_parsed.RData")
if (!file.exists(stan_file)) {
  stop("Stan model not found: ", stan_file,
       ". Run this script from the repository root.")
}
if (!file.exists(data_file)) {
  stop("Prepared dataset not found: ", data_file,
       ". The file must contain the object 'full_parsed'.")
}
out_dir <- file.path("results", "importance")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load into a separate environment to avoid overwriting analysis variables.
data_env <- new.env(parent = baseenv())
loaded_names <- load(data_file, envir = data_env)
if (!("full_parsed" %in% loaded_names)) {
  stop("Input file does not contain the object 'full_parsed': ", data_file)
}
full_parsed <- data_env$full_parsed
rm(data_env)

# 3. Labels and data validation ------------------------------------------------
AU_names <- c("AU01", "AU02", "AU04", "AU05", "AU06", "AU07",
              "AU09", "AU10", "AU12", "AU14", "AU15", "AU17",
              "AU20", "AU23", "AU25", "AU26", "AU45")
Emotion_names <- c("Angry", "Happy", "Sad", "Surprised")
important_dims <- c(3L, 6L, 7L, 8L)
D <- 8L

required_fields <- c("I", "N", "AU", "E", "ID", "Y_Curves", "ASD")
missing_fields <- setdiff(required_fields, names(full_parsed))
if (length(missing_fields)) {
  stop("full_parsed is missing fields: ", paste(missing_fields, collapse = ", "))
}
I <- as.integer(full_parsed$I)
N <- as.integer(full_parsed$N)
K <- length(AU_names)
J <- length(Emotion_names)
Y <- full_parsed$Y_Curves
Time <- nrow(Y)
if (!is.matrix(Y) || !is.numeric(Y) || any(!is.finite(Y))) {
  stop("Y_Curves must be a finite numeric matrix (time x curves).")
}
if (length(I) != 1L || length(N) != 1L || I < 1L || N < 1L ||
    ncol(Y) != N || Time != 232L || length(full_parsed$ASD) != I ||
    any(!full_parsed$ASD %in% c(0, 1)) ||
    length(full_parsed$AU) != N || length(full_parsed$E) != N ||
    length(full_parsed$ID) != N ||
    anyNA(full_parsed$AU) || anyNA(full_parsed$E) ||
    anyNA(full_parsed$ID) ||
    any(!full_parsed$AU %in% seq_len(K)) ||
    any(!full_parsed$E %in% seq_len(J)) ||
    any(!full_parsed$ID %in% seq_len(I))) {
  stop("Prepared data dimensions or index values are inconsistent with ",
       "the D=8 model (232 time points, 17 AUs, 4 emotions).")
}
cat("Loaded prepared data:", data_file, "\n")
cat("Subjects:", I, " Curves:", N, " Time points:", Time, "\n")

# 4. Construct the D=8 Stan data ----------------------------------------------
stan_data <- list(
  I = I, N = N, K = K, J = J, Time = Time, D = D,
  AU = as.integer(full_parsed$AU),
  E = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),
  Y_Curves = Y,
  ASD = as.integer(full_parsed$ASD),
  I_T = diag(Time),
  I_D = diag(D),
  O_D = rep(0, D),
  I_D_4 = 4 * diag(D),
  alpha = 0.1,
  beta = 0.1,
  shrI_D = diag(1e-4, D)
)

# 5. Fit Stan from source data; do not save the fit ----------------------------
# Setting auto_write = FALSE avoids creating a compiled-model cache file in
# the repository. rstan may still use its own temporary working files.
rstan::rstan_options(auto_write = FALSE)
options(mc.cores = max(1L, parallel::detectCores(logical = TRUE)))
cat("Compiling D=8 Stan model...\n")
stan_mod <- rstan::stan_model(file = stan_file, auto_write = FALSE)
cat("Fitting D=8 using mean-field ADVI...\n")
fit_D8 <- rstan::vb(
  object = stan_mod,
  data = stan_data,
  algorithm = "meanfield",
  iter = 45000,
  grad_samples = 2,
  eval_elbo = 100,
  output_samples = 1000,
  seed = 125
)

# Extract ONLY the B matrices required for the importance calculation.
# Avoid extracting F, alpha, or other large arrays unnecessarily.
post <- rstan::extract(fit_D8, pars = "array_of_matrices", permuted = TRUE)
if (!"array_of_matrices" %in% names(post)) {
  stop("Stan fit has no 'array_of_matrices' parameter.")
}
B_draws <- post$array_of_matrices
expected_tail <- c(J, K, D, D)
if (length(dim(B_draws)) != 5L ||
    !identical(as.integer(dim(B_draws)[2:5]), as.integer(expected_tail)) ||
    dim(B_draws)[1] < 2L || any(!is.finite(B_draws))) {
  stop("Unexpected posterior B dimensions or nonfinite values. Expected ",
       "draws x 4 emotions x 17 AUs x 8 rows x 8 columns.")
}
S <- dim(B_draws)[1]
cat("Posterior draws available:", S, "\n")
rm(post, fit_D8, stan_mod, stan_data, full_parsed, Y)
gc(verbose = FALSE)

# 6. Calculate importance for each posterior draw -----------------------------
# Each posterior draw contributes one squared column norm. This preserves
# uncertainty in nonlinear functions of B and yields meaningful posterior
# summaries and 95% credible intervals.
rows <- vector("list", length(important_dims) * J * K)
index <- 0L
for (d in important_dims) {
  for (j in seq_len(J)) {
    for (k in seq_len(K)) {
      index <- index + 1L
      # Force S x D matrix even when a dimension has length one.
      column_draws <- matrix(B_draws[, j, k, , d, drop = FALSE],
                             nrow = S, ncol = D)
      importance <- rowSums(column_draws^2)
      row_mean <- colMeans(column_draws)
      dominant_row <- which.max(colMeans(abs(column_draws)))
      interval <- unname(stats::quantile(importance, c(0.025, 0.975)))
      rows[[index]] <- data.frame(
        Latent_Dimension = d,
        Emotion_Index = j,
        Emotion = Emotion_names[j],
        AU_Index = k,
        AU = AU_names[k],
        Importance_Mean = mean(importance),
        Importance_SD = stats::sd(importance),
        Importance_Q2.5 = interval[1L],
        Importance_Q97.5 = interval[2L],
        Dominant_Row = dominant_row,
        Dominant_Loading_Mean = row_mean[dominant_row],
        stringsAsFactors = FALSE
      )
    }
  }
}
importance_all <- do.call(rbind, rows)
rownames(importance_all) <- NULL
rm(B_draws, rows)
gc(verbose = FALSE)

# 7. Rank and format exactly five combinations per selected dimension ---------
# Stable tie-breaking (emotion index, then AU index) makes rankings
# reproducible if two combinations have exactly the same posterior mean.
ranked <- do.call(rbind, lapply(important_dims, function(d) {
  sub <- importance_all[importance_all$Latent_Dimension == d, , drop = FALSE]
  sub <- sub[order(-sub$Importance_Mean, sub$Emotion_Index,
                   sub$AU_Index), , drop = FALSE]
  sub$Rank <- seq_len(nrow(sub))
  sub
}))
rownames(ranked) <- NULL
top5 <- ranked[ranked$Rank <= 5L, , drop = FALSE]
top5 <- top5[order(top5$Latent_Dimension, top5$Rank), , drop = FALSE]

# Preserve the column names and display format:
formatted <- data.frame(
  Latent_Dimension = top5$Latent_Dimension,
  Rank = top5$Rank,
  Emotion = top5$Emotion,
  AU = top5$AU,
  Importance = sprintf("%.3f", top5$Importance_Mean),
  SD = sprintf("%.3f", top5$Importance_SD),
  CrI_95 = sprintf("%.3f [%.3f, %.3f]", top5$Importance_Mean,
                   top5$Importance_Q2.5, top5$Importance_Q97.5),
  Dominant_Row = top5$Dominant_Row,
  Dominant_Loading = sprintf("%.3f", top5$Dominant_Loading_Mean),
  stringsAsFactors = FALSE
)
stopifnot(nrow(formatted) == 20L,
          all(table(formatted$Latent_Dimension) == 5L),
          nrow(importance_all) == length(important_dims) * J * K)

# 8. Heatmap of ALL 68 emotion-AU combinations per latent dimension -----------
heatmap_data <- importance_all
heatmap_data$Emotion <- factor(heatmap_data$Emotion,
                                levels = Emotion_names)
heatmap_data$AU <- factor(heatmap_data$AU, levels = rev(AU_names))
heatmap_data$Latent_Dimension <- factor(heatmap_data$Latent_Dimension,
                                         levels = important_dims)

p_heatmap <- ggplot2::ggplot(
  heatmap_data,
  ggplot2::aes(x = Emotion, y = AU, fill = Importance_Mean)
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.15) +
  ggplot2::facet_wrap(
    ~ Latent_Dimension, nrow = 1,
    labeller = ggplot2::labeller(
      Latent_Dimension = function(x) paste0("Dimension ", x)
    )
  ) +
  ggplot2::scale_fill_viridis_c(option = "C", name = "Posterior mean\nimportance") +
  ggplot2::labs(
    title = "Emotion–AU loading importance for D=8 model",
    subtitle = "Columns 3, 6, 7, and 8 of the latent regression matrices",
    x = "Emotion", y = "Action unit"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold"),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    panel.grid = ggplot2::element_blank()
  )

# 9. Export ONLY the two requested publication-ready files --------------------
csv_file <- file.path(out_dir,
  "B_Importance_Top5_Formatted_D3_D6_D7_D8.csv")
png_file <- file.path(out_dir,
  "B_Importance_Heatmap_D3_D6_D7_D8.png")

utils::write.csv(formatted, file = csv_file, row.names = FALSE)
ggplot2::ggsave(
  filename = png_file, plot = p_heatmap,
  width = 13, height = 7, units = "in", dpi = 300, bg = "white"
)

cat("\nAnalysis completed. Final outputs:\n",
    normalizePath(csv_file), "\n",
    normalizePath(png_file), "\n", sep = "")
cat("No Stan fit files or intermediate result tables were saved.\n")
