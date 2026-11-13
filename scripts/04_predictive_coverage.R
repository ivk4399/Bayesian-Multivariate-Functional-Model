# ============================================================================
# 04_predictive_coverage.R
# Bayesian Multivariate Functional Model: New-Subject Predictive Coverage (D=8)
# ============================================================================
# PURPOSE
#   Evaluate pointwise posterior predictive coverage of facial Action Unit
#   (AU) intensity trajectories for NEW individuals, separately for ASD and NT,
#   using stratified five-fold subject-level cross-validation.
#
# ANALYSIS WORKFLOW
#   1. Load transformed AU trajectories and compile the Stan model.
#   2. Create five stratified subject-level folds (seed = 123).
#   3. Fit the model to training subjects with mean-field ADVI (45,000
#      iterations, 1,000 draws, latent dimension D = 8).
#   4. For each training-posterior draw, sample NEW latent traits from the
#      N(0,I) prior and simulate ASD status using the logistic model;
#      retain traits for the target diagnostic group (rejection sampling).
#      NEVER condition on held-out AU observations to estimate latent traits.
#   5. Simulate individual AU trajectories, including latent-score and
#      observation noise, and invert the AU transformation to the 0-5 scale.
#   6. Calculate pointwise 50%, 80%, and 95% predictive intervals and assess
#      coverage against observed held-out trajectories.
#   7. Pool coverage over subjects/time within each group x emotion x AU,
#      then export TWO manuscript summary tables.
#
# INPUTS (relative to repository root)
#   GitHub: stan/STAN_file.stan; data/coverage/full_parsed.RData

#
# OUTPUTS (relative to repository root)
#   results/Coverage/Table1_Overall_Group_Coverage_68_Emotion_AU.csv
#      Mean (SD) of pooled 50%, 80%, and 95% coverage across the 68
#      emotion-AU combinations within each group; SD is across combinations.
#   results/Coverage/Table2_Emotion_AU_95_Coverage.csv
#      Pooled pointwise 95% coverage (%) by AU, emotion, and group.
#
# REQUIRED R PACKAGES: rstan, dplyr, tidyr
#
# RUN FROM REPOSITORY ROOT:
#   source("scripts/04_predictive_coverage.R")
#
# REPRODUCIBILITY NOTES
#   Five-fold splits are deterministic given seed = 123. Stan fits are
#   NOT saved or cached; every execution refits all five folds, which can
#   be computationally intensive. Only two summary CSVs are written.
#   Posterior draws are from the mean-field variational approximation, not MCMC.
#   Predictive intervals are POINTWISE for individual trajectories, not
#   simultaneous functional bands or intervals for group-average curves.
#   Held-out diagnostic labels select the group-conditional distribution;
#   held-out AU observations are used ONLY to evaluate predictive coverage.
#   Do not commit restricted participant-level input data to GitHub.
# ============================================================================


#======================================================================
# 0. Packages and RStan settings
#======================================================================

library(rstan)
library(dplyr)
library(tidyr)

rstan_options(auto_write = TRUE)

options(
  mc.cores = max(
    1L,
    parallel::detectCores(logical = FALSE)
  )
)



#======================================================================
# 1. Paths and input data
#======================================================================

# Run from the repository root. Supported layouts:
#   GitHub: stan/STAN_file.stan and data/coverage/full_parsed.RData
#   Local:  STAN_file.stan and Data/ELBOW/full_parsed.RData


repository_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

find_first_existing <- function(paths) {
  found <- paths[file.exists(paths)]
  if (!length(found)) return(NULL)
  normalizePath(found[1], winslash = "/", mustWork = TRUE)
}

stan_file <- find_first_existing(file.path(
  repository_root, c("stan/STAN_file.stan", "STAN_file.stan")
))
if (is.null(stan_file)) {
  stop("Cannot locate STAN_file.stan. Set the working directory to the repository root.")
}

# Load the prepared data from an .RData workspace
data_file <- find_first_existing(file.path(
  repository_root,
  c("data/coverage/full_parsed.RData")))

if (is.null(data_file)) {
  stop(paste0(
    "Cannot find full_parsed.RData. Expected either:\n  ",
    file.path(repository_root, "data/coverage/full_parsed.RData"),
    "\nCheck the exact filename with list.files('Data/ELBOW')."
  ))
}

# Load into a dedicated environment to avoid replacing existing objects.
data_env <- new.env(parent = globalenv())
loaded_names <- load(data_file, envir = data_env)
if (!("full_parsed" %in% loaded_names)) {
  stop(paste0(
    "The .RData file must contain an object named 'full_parsed'. ",
    "Objects found: ", paste(loaded_names, collapse = ", ")
  ))
}
full_parsed <- data_env$full_parsed
rm(data_env)

output_dir <- file.path(repository_root, "results", "Coverage")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Repository root:", repository_root, "\n")
cat("Stan file:", stan_file, "\n")
cat("RData file:", data_file, "\n")
cat("Results directory:", output_dir, "\n")

#======================================================================
# 2. Labels and model settings
#======================================================================

Emotion_names <- c(
  "Angry",
  "Happy",
  "Sad",
  "Surprised"
)

AU_names <- c(
  "AU01", "AU02", "AU04", "AU05",
  "AU06", "AU07", "AU09", "AU10",
  "AU12", "AU14", "AU15", "AU17",
  "AU20", "AU23", "AU25", "AU26",
  "AU45"
)

D <- 8L

K_folds <- 5L

n_predictive_draws <- 1000L

c_offset <- 0.01

seed <- 123L


#======================================================================
# 3. Construct complete Stan data
#======================================================================

stan_data_full <- list(

  I = full_parsed$I,

  N = full_parsed$N,

  K = length(AU_names),

  J = length(Emotion_names),

  Time = nrow(full_parsed$Y_Curves),

  D = D,

  AU = as.integer(full_parsed$AU),

  E = as.integer(full_parsed$E),

  ID = as.integer(full_parsed$ID),

  Y_Curves = full_parsed$Y_Curves,

  ASD = as.integer(full_parsed$ASD),

  I_T = diag(nrow(full_parsed$Y_Curves)),

  I_D = diag(D),

  O_D = rep(0, D),

  I_D_4 = 4 * diag(D),

  alpha = 0.1,

  beta = 0.1,

  shrI_D = diag(1e-4, D)
)

stopifnot(
  length(stan_data_full$ASD) == stan_data_full$I,
  length(stan_data_full$ID) == stan_data_full$N,
  ncol(stan_data_full$Y_Curves) == stan_data_full$N,
  all(stan_data_full$ASD %in% c(0L, 1L)),
  all(stan_data_full$AU %in% seq_along(AU_names)),
  all(stan_data_full$E %in% seq_along(Emotion_names)),
  all(stan_data_full$ID %in% seq_len(stan_data_full$I))
)

cat(
  "Subjects:", stan_data_full$I,
  "\nCurves:", stan_data_full$N,
  "\nTime points:", stan_data_full$Time,
  "\nLatent dimension:", D,
  "\n"
)

print(table(stan_data_full$ASD))


#======================================================================
# 4. Create stratified five-fold subject split
#======================================================================

make_stratified_folds <- function(
    y,
    K = 5,
    seed = 123
) {

  set.seed(seed)

  folds <- vector("list", K)

  for (g in sort(unique(y))) {

    group_subjects <- sample(which(y == g))

    assignment <- rep(
      seq_len(K),
      length.out = length(group_subjects)
    )

    for (k in seq_len(K)) {

      folds[[k]] <- c(
        folds[[k]],
        group_subjects[assignment == k]
      )
    }
  }

  lapply(folds, sort)
}

folds <- make_stratified_folds(
  y = stan_data_full$ASD,
  K = K_folds,
  seed = seed
)

fold_composition <- bind_rows(
  lapply(seq_along(folds), function(k) {

    ids <- folds[[k]]

    data.frame(
      Fold = k,
      Group = c("NT", "ASD"),
      Number_Subjects = c(
        sum(stan_data_full$ASD[ids] == 0),
        sum(stan_data_full$ASD[ids] == 1)
      )
    )
  })
)

print(fold_composition)


#======================================================================
# 5. Subset Stan data by training subjects
#======================================================================

subset_stan_data_subjects <- function(
    dat,
    keep_subjects
) {

  keep_subjects <- sort(unique(keep_subjects))

  keep_curves <- dat$ID %in% keep_subjects

  new_ID <- match(
    dat$ID[keep_curves],
    keep_subjects
  )

  list(

    I = length(keep_subjects),

    N = sum(keep_curves),

    K = dat$K,

    J = dat$J,

    Time = dat$Time,

    D = dat$D,

    AU = dat$AU[keep_curves],

    E = dat$E[keep_curves],

    ID = as.integer(new_ID),

    Y_Curves = dat$Y_Curves[
      ,
      keep_curves,
      drop = FALSE
    ],

    ASD = dat$ASD[keep_subjects],

    I_T = dat$I_T,

    I_D = dat$I_D,

    O_D = dat$O_D,

    I_D_4 = dat$I_D_4,

    alpha = dat$alpha,

    beta = dat$beta,

    shrI_D = dat$shrI_D
  )
}


#======================================================================
# 6. Inverse transformation to AU intensity scale
#======================================================================

inverse_AU_transform <- function(
    x,
    c = 0.01
) {

  y <- (5 + 2 * c) * plogis(x) - c

  pmin(
    pmax(y, 0),
    5
  )
}


#======================================================================
# 7. Construct held-out curve information
#======================================================================

create_test_curve_info <- function(
    dat,
    test_subjects
) {

  keep <- dat$ID %in% test_subjects

  indices <- which(keep)

  subject_ids <- dat$ID[indices]

  data.frame(

    Full_Curve_Index = indices,

    Subject = subject_ids,

    ASD_Status = dat$ASD[subject_ids],

    Group = ifelse(
      dat$ASD[subject_ids] == 1,
      "ASD",
      "NT"
    ),

    Emotion_Index = dat$E[indices],

    AU_Index = dat$AU[indices],

    Emotion = Emotion_names[dat$E[indices]],

    AU = AU_names[dat$AU[indices]]
  )
}


#======================================================================
# 8. Generate NEW latent traits conditional on diagnostic group
#
# Joint generative model:
#
# theta ~ MVN(0, I_D)
#
# ASD | theta ~ Bernoulli(
#   logit^{-1}(alpha0 + alpha_lr' theta)
# )
#
# To obtain theta | ASD = g:
#   1. Generate theta from its prior.
#   2. Generate ASD from the logistic model.
#   3. Retain theta only when generated ASD equals g.
#
# IMPORTANT:
# No observed held-out AU trajectories are used.
#======================================================================

sample_new_theta_by_group <- function(
    group_status,
    alpha0,
    alpha_lr,
    D,
    batch_size = 256L,
    max_proposals = 100000L
) {

  stopifnot(
    group_status %in% c(0L, 1L),
    length(alpha_lr) == D,
    is.finite(alpha0),
    all(is.finite(alpha_lr))
  )

  proposals <- 0L

  while (proposals < max_proposals) {

    n <- min(
      batch_size,
      max_proposals - proposals
    )

    theta_candidates <- matrix(
      rnorm(n * D),
      nrow = n,
      ncol = D
    )

    linear_predictor <- as.numeric(
      alpha0 + theta_candidates %*% alpha_lr
    )

    probabilities <- plogis(linear_predictor)

    simulated_status <- rbinom(
      n,
      size = 1,
      prob = probabilities
    )

    accepted <- which(
      simulated_status == group_status
    )

    if (length(accepted) > 0) {

      return(
        as.numeric(
          theta_candidates[accepted[1], ]
        )
      )
    }

    proposals <- proposals + n
  }

  stop(
    "Could not sample theta for group ",
    group_status,
    ". Check the logistic parameters."
  )
}


#======================================================================
# 9. Generate individual-level posterior predictive trajectories
#
# For every posterior draw:
#
#  1. Extract global model parameters.
#  2. Generate a NEW theta for each held-out subject's group.
#  3. Generate latent AU scores.
#  4. Add latent-score variability.
#  5. Generate transformed AU trajectories.
#  6. Add observation-level variability.
#  7. Back-transform to the original AU intensity scale.
#
# Held-out AU values are not used for prediction.
#======================================================================

generate_heldout_predictions <- function(
    post,
    test_curve_info,
    max_draws = 1000,
    c_offset = 0.01,
    seed = 123
) {

  set.seed(seed)

  S_total <- dim(post$F)[1]

  Time <- dim(post$F)[2]

  D <- dim(post$F)[3] - 1L

  N_test_curves <- nrow(test_curve_info)

  n_use <- min(max_draws, S_total)

  draw_indices <- unique(
    round(
      seq(
        1,
        S_total,
        length.out = n_use
      )
    )
  )

  n_use <- length(draw_indices)

  subject_ids <- sort(
    unique(test_curve_info$Subject)
  )

  n_subjects <- length(subject_ids)

  group_by_subject <- vapply(
    subject_ids,
    function(id) {

      statuses <- unique(
        test_curve_info$ASD_Status[
          test_curve_info$Subject == id
        ]
      )

      if (length(statuses) != 1L) {
        stop("Inconsistent subject diagnostic status.")
      }

      as.integer(statuses)
    },
    integer(1)
  )

  # Dimensions: posterior draw x curve x time
  Y_rep_array <- array(
    NA_real_,
    dim = c(n_use, N_test_curves, Time)
  )

  # Dimensions: posterior draw x subject x latent dimension
  theta_new_array <- array(
    NA_real_,
    dim = c(n_use, n_subjects, D)
  )

  for (ss in seq_along(draw_indices)) {

    s <- draw_indices[ss]

    if (ss %% 25 == 0) {
      message(
        "Predictive draw ",
        ss,
        " of ",
        n_use
      )
    }

    #--------------------------------------------------------------
    # 9.1 Extract posterior parameters
    #--------------------------------------------------------------

    F_s <- matrix(
      post$F[s, , ],
      nrow = Time,
      ncol = D + 1L
    )

    f0_s <- F_s[, 1]

    F_star_s <- F_s[
      ,
      2:(D + 1L),
      drop = FALSE
    ]

    ksi_s <- array(
      post$ksi[s, , , ],
      dim = dim(post$ksi)[-1]
    )

    B_s <- array(
      post$array_of_matrices[s, , , , ],
      dim = dim(post$array_of_matrices)[-1]
    )

    alpha0_s <- as.numeric(
      post$alpha0[s]
    )

    alpha_lr_s <- as.numeric(
      post$alpha_lr[s, ]
    )

    sigma_lambda_s <- as.numeric(
      post$sigma_lambda[s]
    )

    sigma_y_s <- as.numeric(
      post$sigma_y[s]
    )

    if (
      length(alpha_lr_s) != D ||
      !is.finite(sigma_lambda_s) ||
      !is.finite(sigma_y_s) ||
      sigma_lambda_s <= 0 ||
      sigma_y_s <= 0
    ) {
      stop("Invalid posterior parameter draw.")
    }

    #--------------------------------------------------------------
    # 9.2 Generate NEW theta for each subject
    #
    # One theta per subject per posterior draw.
    # Shared across all emotion-AU trajectories for that subject.
    #--------------------------------------------------------------

    for (ii in seq_along(subject_ids)) {

      theta_new_array[ss, ii, ] <-
        sample_new_theta_by_group(

          group_status = group_by_subject[ii],

          alpha0 = alpha0_s,

          alpha_lr = alpha_lr_s,

          D = D
        )
    }

    #--------------------------------------------------------------
    # 9.3 Generate each individual AU trajectory
    #--------------------------------------------------------------

    for (cc in seq_len(N_test_curves)) {

      subject_id <- test_curve_info$Subject[cc]

      ii <- match(
        subject_id,
        subject_ids
      )

      j <- test_curve_info$Emotion_Index[cc]

      k <- test_curve_info$AU_Index[cc]

      theta_i_s <- theta_new_array[
        ss,
        ii,
      ]

      xi_jk_s <- as.numeric(
        ksi_s[j, , k]
      )

      B_jk_s <- matrix(
        B_s[j, k, , ],
        nrow = D,
        ncol = D
      )

      # Latent AU score
      lambda_mean_s <-
        xi_jk_s +
        as.numeric(
          B_jk_s %*% theta_i_s
        )

      # Latent-score variability
      lambda_rep_s <-
        lambda_mean_s +
        rnorm(
          D,
          mean = 0,
          sd = sigma_lambda_s
        )

      # Expected transformed trajectory
      fitted_curve_s <-
        f0_s +
        as.numeric(
          F_star_s %*% lambda_rep_s
        )

      # Observation-level variability
      Y_rep_transformed_s <-
        fitted_curve_s +
        rnorm(
          Time,
          mean = 0,
          sd = sigma_y_s
        )

      # Original AU intensity scale
      Y_rep_array[ss, cc, ] <-
        inverse_AU_transform(
          Y_rep_transformed_s,
          c = c_offset
        )
    }
  }

  list(
    Y_rep_array = Y_rep_array,
    theta_new_array = theta_new_array,
    draw_indices = draw_indices
  )
}


#======================================================================
# 10. Calculate individual-level predictive intervals
#
# For each held-out AU curve and each time point:
#
#  50% PI: 25th and 75th percentiles
#  80% PI: 10th and 90th percentiles
#  95% PI: 2.5th and 97.5th percentiles
#
# These are NOT intervals for group-average curves.
#======================================================================

calculate_predictive_intervals <- function(
    Y_rep_array,
    Y_observed,
    test_curve_info,
    fold_number
) {

  S <- dim(Y_rep_array)[1]

  N_test_curves <- dim(Y_rep_array)[2]

  Time <- dim(Y_rep_array)[3]

  result_list <- vector(
    "list",
    N_test_curves
  )

  for (cc in seq_len(N_test_curves)) {

    prediction_draws <- matrix(
      Y_rep_array[, cc, ],
      nrow = S,
      ncol = Time
    )

    q <- apply(
      prediction_draws,
      2,
      quantile,
      probs = c(
        0.025,
        0.10,
        0.25,
        0.75,
        0.90,
        0.975
      ),
      na.rm = TRUE
    )

    result_list[[cc]] <- data.frame(

      Fold = fold_number,

      Curve = cc,

      Subject = test_curve_info$Subject[cc],

      Group = test_curve_info$Group[cc],

      ASD_Status = test_curve_info$ASD_Status[cc],

      Emotion = test_curve_info$Emotion[cc],

      AU = test_curve_info$AU[cc],

      Time = seq_len(Time),

      Observed = Y_observed[, cc],

      Predictive_Mean = colMeans(
        prediction_draws,
        na.rm = TRUE
      ),

      Lower_50 = q[3, ],

      Upper_50 = q[4, ],

      Lower_80 = q[2, ],

      Upper_80 = q[5, ],

      Lower_95 = q[1, ],

      Upper_95 = q[6, ]
    )
  }

  bind_rows(result_list) %>%
    mutate(

      Covered_50 =
        Observed >= Lower_50 &
        Observed <= Upper_50,

      Covered_80 =
        Observed >= Lower_80 &
        Observed <= Upper_80,

      Covered_95 =
        Observed >= Lower_95 &
        Observed <= Upper_95
    )
}


#======================================================================
# 11. Summarize coverage by subject, emotion, and AU
#======================================================================

summarize_subject_emotion_AU <- function(
    interval_data
) {

  interval_data %>%

    group_by(
      Fold,
      Subject,
      Group,
      ASD_Status,
      Emotion,
      AU
    ) %>%

    summarise(

      Number_Curves = n_distinct(Curve),

      Number_Time_Points = n(),

      Observed_Mean = mean(Observed),

      Predictive_Mean = mean(Predictive_Mean),

      Bias = mean(
        Predictive_Mean - Observed
      ),

      Mean_Absolute_Error = mean(
        abs(Predictive_Mean - Observed)
      ),

      Coverage_50 = mean(Covered_50),

      Coverage_80 = mean(Covered_80),

      Coverage_95 = mean(Covered_95),

      Covered_Time_Points_50 = sum(Covered_50),

      Covered_Time_Points_80 = sum(Covered_80),

      Covered_Time_Points_95 = sum(Covered_95),

      .groups = "drop"
    )
}


#======================================================================
# 12. Compile Stan model
#======================================================================

stan_mod_D8 <- rstan::stan_model(
  file = stan_file
)

#======================================================================
# 13. Fit five folds and evaluate predictive coverage
#
# Stan fits are retained in memory only for the current fold.
# No Stan fit, posterior-draw array, or subject-level output is saved.
# Re-running the script refits all five folds.
#======================================================================

run_coverage_analysis <- function() {

  all_fold_results <- vector("list", K_folds)
  all_subjects <- seq_len(stan_data_full$I)

  for (fold_number in seq_len(K_folds)) {

    cat("\n========================================\n",
        "Held-out fold:", fold_number, "\n",
        "========================================\n")

    test_subjects <- folds[[fold_number]]
    train_subjects <- setdiff(all_subjects, test_subjects)
    train_dat <- subset_stan_data_subjects(stan_data_full, train_subjects)

    cat("Training subjects:", length(train_subjects),
        "\nHeld-out subjects:", length(test_subjects), "\n")

    #--------------------------------------------------------------
    # 13.1 Fit training-fold model with mean-field ADVI
    #      No fitted model is written to disk.
    #--------------------------------------------------------------
    fit_fold <- rstan::vb(
      object = stan_mod_D8,
      data = train_dat,
      algorithm = "meanfield",
      iter = 45000,
      grad_samples = 4,
      eval_elbo = 200,
      output_samples = 1000,
      seed = seed + fold_number
    )

    #--------------------------------------------------------------
    # 13.2 Extract approximate posterior draws in memory
    #--------------------------------------------------------------
    post_fold <- rstan::extract(
      fit_fold,
      pars = c("F", "ksi", "array_of_matrices", "sigma_lambda",
               "sigma_y", "alpha0", "alpha_lr"),
      permuted = TRUE
    )

    #--------------------------------------------------------------
    # 13.3 Prepare held-out observed curves for evaluation ONLY
    #--------------------------------------------------------------
    test_curve_info <- create_test_curve_info(
      dat = stan_data_full,
      test_subjects = test_subjects
    )

    Y_test_transformed <- stan_data_full$Y_Curves[
      , test_curve_info$Full_Curve_Index, drop = FALSE
    ]
    Y_test_original <- inverse_AU_transform(
      Y_test_transformed, c = c_offset
    )

    #--------------------------------------------------------------
    # 13.4 Predict NEW subjects conditional on diagnostic group
    #      Do NOT estimate theta using held-out AU trajectories.
    #--------------------------------------------------------------
    predictions <- generate_heldout_predictions(
      post = post_fold,
      test_curve_info = test_curve_info,
      max_draws = n_predictive_draws,
      c_offset = c_offset,
      seed = seed + fold_number
    )

    #--------------------------------------------------------------
    # 13.5 Construct pointwise intervals and calculate coverage
    #--------------------------------------------------------------
    interval_data <- calculate_predictive_intervals(
      Y_rep_array = predictions$Y_rep_array,
      Y_observed = Y_test_original,
      test_curve_info = test_curve_info,
      fold_number = fold_number
    )

    fold_summary <- summarize_subject_emotion_AU(interval_data)
    all_fold_results[[fold_number]] <- fold_summary

    cat("Completed fold:", fold_number, "\n")

    #--------------------------------------------------------------
    # 13.6 Release large fold-specific objects from memory
    #      Nothing is saved for the fitted model.
    #--------------------------------------------------------------
    rm(fit_fold, post_fold, predictions, interval_data, fold_summary,
       train_dat, test_curve_info, Y_test_transformed, Y_test_original)
    gc()
  }

  dplyr::bind_rows(all_fold_results)
}

#======================================================================
# 14. Run the five-fold predictive evaluation
#======================================================================

all_fold_subject_emotion_AU_results <-
  run_coverage_analysis()


#======================================================================
# 15. Calculate pooled coverage by group, emotion, and AU
#
# Pooled coverage:
#
#   Total covered time points / Total observed time points
#
# There are:
#   2 groups x 4 emotions x 17 AUs = 136 cells
#======================================================================

coverage_by_cell <-
  all_fold_subject_emotion_AU_results %>%

  group_by(
    Group,
    Emotion,
    AU
  ) %>%

  summarise(

    Pooled_Coverage_50 =
      sum(Covered_Time_Points_50) /
      sum(Number_Time_Points),

    Pooled_Coverage_80 =
      sum(Covered_Time_Points_80) /
      sum(Number_Time_Points),

    Pooled_Coverage_95 =
      sum(Covered_Time_Points_95) /
      sum(Number_Time_Points),

    .groups = "drop"
  )

if (nrow(coverage_by_cell) != 136L) {
  stop(
    "Expected 136 group-emotion-AU coverage cells."
  )
}


#======================================================================
# 16. TABLE 1: Overall group coverage
#
# Mean (SD) across the 68 emotion-AU combinations
# within each diagnostic group.
#
# SD is across emotion-AU combinations,
# NOT across subjects.
#======================================================================

format_mean_sd <- function(x) {

  sprintf(
    "%.1f (%.1f)",
    100 * mean(x),
    100 * sd(x)
  )
}

Table1_Overall_Group_Coverage <-
  coverage_by_cell %>%

  group_by(Group) %>%

  summarise(

    `50% PI Coverage, % (SD)` =
      format_mean_sd(Pooled_Coverage_50),

    `80% PI Coverage, % (SD)` =
      format_mean_sd(Pooled_Coverage_80),

    `95% PI Coverage, % (SD)` =
      format_mean_sd(Pooled_Coverage_95),

    .groups = "drop"
  ) %>%

  arrange(
    match(Group, c("ASD", "NT"))
  )

write.csv(

  Table1_Overall_Group_Coverage,

  file = file.path(
    output_dir,
    "Table1_Overall_Group_Coverage_68_Emotion_AU.csv"
  ),

  row.names = FALSE
)

print(Table1_Overall_Group_Coverage)


#======================================================================
# 17. TABLE 2: Detailed 95% predictive coverage
#
# One row per AU.
#
# Columns:
#   Angry_ASD, Angry_NT,
#   Happy_ASD, Happy_NT,
#   Sad_ASD, Sad_NT,
#   Surprised_ASD, Surprised_NT
#
# Entries are percentages to one decimal place.
#======================================================================

Table2_Emotion_AU_95_Coverage <-
  coverage_by_cell %>%

  mutate(

    Column = paste(
      Emotion,
      Group,
      sep = "_"
    ),

    Coverage = sprintf(
      "%.1f",
      100 * Pooled_Coverage_95
    )
  ) %>%

  select(
    AU,
    Column,
    Coverage
  ) %>%

  pivot_wider(

    names_from = Column,

    values_from = Coverage
  ) %>%

  arrange(
    match(AU, AU_names)
  ) %>%

  select(

    AU,

    Angry_ASD,
    Angry_NT,

    Happy_ASD,
    Happy_NT,

    Sad_ASD,
    Sad_NT,

    Surprised_ASD,
    Surprised_NT
  )

write.csv(

  Table2_Emotion_AU_95_Coverage,

  file = file.path(
    output_dir,
    "Table2_Emotion_AU_95_Coverage.csv"
  ),

  row.names = FALSE
)


#======================================================================
# 18. Final verification
#======================================================================

cat(
  "\n========================================\n",
  "COVERAGE ANALYSIS COMPLETED\n",
  "========================================\n"
)

cat(
  "Number of held-out subjects:",
  n_distinct(
    all_fold_subject_emotion_AU_results$Subject
  ),
  "\n"
)

cat(
  "Number of group-emotion-AU cells:",
  nrow(coverage_by_cell),
  "\n"
)

cat(
  "\nFinal files:\n",
  file.path(
    output_dir,
    "Table1_Overall_Group_Coverage_68_Emotion_AU.csv"
  ),
  "\n",
  file.path(
    output_dir,
    "Table2_Emotion_AU_95_Coverage.csv"
  ),
  "\n"
)

print(Table2_Emotion_AU_95_Coverage)
