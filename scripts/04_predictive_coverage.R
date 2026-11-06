# ============================================================================
# 04_predictive_coverage.R
# Bayesian Multivariate Functional Model: Held-Out Predictive Coverage (D = 8)
# ============================================================================
# PURPOSE
#   Evaluate pointwise posterior predictive interval coverage of facial Action
#   Unit (AU) intensity trajectories using stratified five-fold subject-level
#   cross-validation. Report coverage separately for ASD and NT participants.
#
# ANALYSIS WORKFLOW
#   1. Load the prepared transformed trajectory data and compile the Stan model.
#   2. Create five stratified subject-level folds (seed = 123).
#   3. Fit the Bayesian model to four folds at a time using mean-field ADVI
#      (45,000 iterations, 1,000 posterior draws, D = 8).
#   4. Estimate held-out subjects' latent traits conditional on their observed
#      trajectories and the training-fold posterior parameters.
#   5. Simulate held-out predictive trajectories, including latent-score and
#      observation noise; transform predictions to the original AU scale.
#   6. Calculate empirical coverage of pointwise 50%, 80%, and 95% intervals.
#   7. Aggregate coverage over time points for each diagnostic group, emotion,
#      and AU; produce exactly TWO publication-ready summary tables.
#
# INPUTS (paths relative to repository root)
#   stan/STAN_file.stan
#   data/coverage/full_parsed.RData
#
# OUTPUTS (automatically saved to results/Coverage/)
#   Table1_Overall_Group_Coverage_Emotion_AU.csv
#      Group-specific mean (SD) of pooled 50%, 80%, and 95% coverage across
#      emotion-by-AU combinations. SD is across combinations, NOT subjects.
#   Table2_Emotion_AU_95_Coverage.csv
#      Pooled pointwise 95% coverage (%) for each AU, emotion, and group.
#
# 
# REQUIRED R PACKAGES: rstan, dplyr, tidyr
#
# RUN FROM REPOSITORY ROOT:
#   source("scripts/04_predictive_coverage.R")
#
# REPRODUCIBILITY NOTES
#   Stan fold fits are written to a temporary working directory and removed
#   after successful execution (or on error); only the two CSVs are retained.
#   Re-fitting can be computationally intensive, and small numerical variation
#   across software environments is possible.. Held-out latent traits are
#   estimated using the held-out observed curves, so these are conditional
#   trajectory predictive-coverage checks, NOT predictions for unseen curves
#   without conditioning on the participant's observed trajectory data.
# ============================================================================

#======================================================================
# 0. Load required R packages and configure RStan
#======================================================================

suppressPackageStartupMessages({
  library(rstan)
  library(dplyr)
  library(tidyr)
})

# Enable automatic saving of compiled Stan models.
rstan::rstan_options(auto_write = TRUE)

# Configure parallel processing using available physical CPU cores.
cores <- parallel::detectCores(logical = FALSE)
options(mc.cores = if (is.na(cores)) 1L else max(1L, cores))


#======================================================================
# 1. Define input and output paths
#======================================================================

# All paths are relative to the GitHub repository root.
# Run this script from the repository root directory.

# Stan model specification.
stan_file <- file.path("stan", "STAN_file.stan")

# Prepared dataset stored as an RData file.
data_rdata <- file.path("data", "coverage", "full_parsed.RData")

# Directory for the two final posterior predictive coverage tables.
output_dir <- file.path("results", "Coverage")


#======================================================================
# 2. Verify required input files
#======================================================================

# Check that the Stan model exists.
if (!file.exists(stan_file)) {
  stop(
    "Missing Stan model: ", stan_file,
    ". Run source() from the repository root and check the filename."
  )
}

# Check that the prepared dataset exists.
if (!file.exists(data_rdata)) {
  stop(
    "Missing prepared data file: ", data_rdata,
    ". Check that full_parsed.RData is located in data/coverage/."
  )
}


#======================================================================
# 3. Load the prepared dataset
#======================================================================

# Load the RData file into a separate environment to avoid
# unintentionally overwriting objects in the global environment.
data_env <- new.env(parent = baseenv())

load(data_rdata, envir = data_env)

# Verify that the RData file contains the expected object.
if (!exists("full_parsed", envir = data_env, inherits = FALSE)) {
  stop(
    "The RData file must contain an object named 'full_parsed'."
  )
}

# Extract the prepared dataset.
full_parsed <- data_env$full_parsed

# Remove the temporary environment.
rm(data_env)


#======================================================================
# 4. Validate the structure of the prepared dataset
#======================================================================

# Required variables for constructing the Stan data list.
required_fields <- c(
  "I",
  "N",
  "AU",
  "E",
  "ID",
  "Y_Curves",
  "ASD"
)

# Identify any missing variables.
missing_fields <- setdiff(
  required_fields,
  names(full_parsed)
)

if (length(missing_fields) > 0) {
  stop(
    "Prepared data missing fields: ",
    paste(missing_fields, collapse = ", ")
  )
}

# Check consistency between participant counts, curve counts,
# and the dimensions of the corresponding data objects.
stopifnot(
  length(full_parsed$ASD) == full_parsed$I,
  ncol(full_parsed$Y_Curves) == full_parsed$N,
  length(full_parsed$AU) == full_parsed$N,
  length(full_parsed$E) == full_parsed$N,
  length(full_parsed$ID) == full_parsed$N
)

cat("Prepared dataset loaded and validated successfully.\n")
cat("Number of participants:", full_parsed$I, "\n")
cat("Number of AU trajectories:", full_parsed$N, "\n")
cat("Number of time points:", nrow(full_parsed$Y_Curves), "\n")


#======================================================================
# 5. Create the output directory
#======================================================================

# Create the results directory if it does not already exist.
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("Results will be saved to:", output_dir, "\n")

Emotion_names <- c("Angry", "Happy", "Sad", "Surprised")
AU_names <- c("AU01", "AU02", "AU04", "AU05", "AU06", "AU07",
              "AU09", "AU10", "AU12", "AU14", "AU15", "AU17",
              "AU20", "AU23", "AU25", "AU26", "AU45")
D <- 8L
c_offset <- 0.01
stan_data_full <- list(
  I = full_parsed$I, N = full_parsed$N,
  K = length(AU_names), J = length(Emotion_names),
  Time = nrow(full_parsed$Y_Curves), D = D,
  AU = as.integer(full_parsed$AU),
  E = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),
  Y_Curves = full_parsed$Y_Curves,
  ASD = as.integer(full_parsed$ASD),
  I_T = diag(nrow(full_parsed$Y_Curves)), I_D = diag(D),
  O_D = rep(0, D), I_D_4 = 4 * diag(D),
  alpha = 0.1, beta = 0.1, shrI_D = diag(1e-4, D)
)
stopifnot(length(stan_data_full$ASD) == stan_data_full$I,
          length(stan_data_full$ID) == stan_data_full$N,
          ncol(stan_data_full$Y_Curves) == stan_data_full$N)

# Modeling and predictive-interval helper functions:
make_stratified_folds <- function(
    y,
    K = 5,
    seed = 123
) {

  set.seed(seed)

  folds <- vector(
    mode = "list",
    length = K
  )

  for (g in sort(unique(y))) {

    group_subjects <- which(
      y == g
    )

    group_subjects <- sample(
      group_subjects
    )

    fold_assignment <- rep(
      seq_len(K),
      length.out = length(group_subjects)
    )

    for (k in seq_len(K)) {

      folds[[k]] <- c(
        folds[[k]],
        group_subjects[
          fold_assignment == k
        ]
      )
    }
  }

  lapply(
    folds,
    sort
  )
}

subset_stan_data_subjects <- function(
    dat,
    keep_subjects
) {

  keep_subjects <- sort(
    unique(keep_subjects)
  )

  keep_observations <-
    dat$ID %in% keep_subjects

  new_ID <- match(
    dat$ID[keep_observations],
    keep_subjects
  )

  list(

    I = length(keep_subjects),

    N = sum(keep_observations),

    K = dat$K,

    J = dat$J,

    Time = dat$Time,

    D = dat$D,

    AU = dat$AU[
      keep_observations
    ],

    E = dat$E[
      keep_observations
    ],

    ID = as.integer(
      new_ID
    ),

    Y_Curves = dat$Y_Curves[
      ,
      keep_observations,
      drop = FALSE
    ],

    ASD = dat$ASD[
      keep_subjects
    ],

    I_T = dat$I_T,

    I_D = dat$I_D,

    O_D = dat$O_D,

    I_D_4 = dat$I_D_4,

    alpha = dat$alpha,

    beta = dat$beta,

    shrI_D = dat$shrI_D
  )
}

fit_all_folds_D8 <- function(
    stan_data_full,
    folds,
    stan_mod,
    fit_output_dir,
    iter = 45000,
    grad_samples = 4,
    eval_elbo = 200,
    output_samples = 1000,
    seed = 123
) {

  fit_file_paths <- character(
    length(folds)
  )

  all_subjects <- seq_len(
    stan_data_full$I
  )

  for (held_out_fold in seq_along(folds)) {

    cat(
      "\n=================================================\n"
    )

    cat(
      "Held-out fold:",
      held_out_fold,
      "\n"
    )

    cat(
      "=================================================\n"
    )

    test_subjects <-
      folds[[held_out_fold]]

    train_subjects <- setdiff(
      all_subjects,
      test_subjects
    )

    train_dat_D8 <- subset_stan_data_subjects(
      dat = stan_data_full,
      keep_subjects = train_subjects
    )

    cat(
      "Training subjects:",
      length(train_subjects),
      "\n"
    )

    cat(
      "Held-out subjects:",
      length(test_subjects),
      "\n"
    )

    cat(
      "Training curves:",
      train_dat_D8$N,
      "\n"
    )

    cat(
      "Training group counts:\n"
    )

    print(
      table(train_dat_D8$ASD)
    )

    cat(
      "Held-out group counts:\n"
    )

    print(
      table(
        stan_data_full$ASD[
          test_subjects
        ]
      )
    )

    fit_D8_fold <- rstan::vb(

      object = stan_mod,

      data = train_dat_D8,

      algorithm = "meanfield",

      iter = iter,

      grad_samples = grad_samples,

      eval_elbo = eval_elbo,

      output_samples = output_samples,

      seed = seed + held_out_fold
    )

    fit_file <- file.path(
      fit_output_dir,
      paste0(
        "fit_D8_heldout_fold_",
        held_out_fold,
        ".RData"
      )
    )

    save(
      fit_D8_fold,
      train_dat_D8,
      train_subjects,
      test_subjects,
      held_out_fold,
      folds,
      stan_data_full,
      file = fit_file
    )

    fit_file_paths[
      held_out_fold
    ] <- fit_file

    cat(
      "Saved:",
      fit_file,
      "\n"
    )

    rm(
      fit_D8_fold,
      train_dat_D8
    )

    gc()
  }

  save(
    fit_file_paths,
    folds,
    file = file.path(
      fit_output_dir,
      "fit_file_index.RData"
    )
  )

  invisible(
    fit_file_paths
  )
}

inverse_AU_transform <- function(
    x,
    c = 0.01
) {

  y <- (5 + 2 * c) *
    plogis(x) -
    c

  pmin(
    pmax(y, 0),
    5
  )
}

create_test_curve_info <- function(
    stan_data_full,
    test_subjects,
    Emotion_names,
    AU_names
) {

  keep_test_curves <-
    stan_data_full$ID %in%
    test_subjects

  full_curve_indices <- which(
    keep_test_curves
  )

  subject_ids <- stan_data_full$ID[
    keep_test_curves
  ]

  data.frame(

    Test_Curve_Index =
      seq_along(full_curve_indices),

    Full_Curve_Index =
      full_curve_indices,

    Original_Subject_ID =
      subject_ids,

    AU_Index =
      stan_data_full$AU[
        keep_test_curves
      ],

    Emotion_Index =
      stan_data_full$E[
        keep_test_curves
      ],

    ASD_Status =
      stan_data_full$ASD[
        subject_ids
      ]

  ) %>%

    mutate(

      Group = ifelse(
        ASD_Status == 1,
        "ASD",
        "NT"
      ),

      Emotion =
        Emotion_names[
          Emotion_Index
        ],

      AU =
        AU_names[
          AU_Index
        ]
    )
}

apply_Cinv_woodbury <- function(
    V,
    F_star,
    sigma_lambda,
    sigma_y
) {

  D <- ncol(F_star)

  sigma_lambda2 <-
    sigma_lambda^2

  sigma_y2 <-
    sigma_y^2

  if (
    !is.finite(sigma_lambda2) ||
    !is.finite(sigma_y2) ||
    sigma_lambda2 <= 0 ||
    sigma_y2 <= 0
  ) {

    stop(
      "sigma_lambda and sigma_y must be positive."
    )
  }

  V_is_vector <-
    is.null(dim(V))

  V_matrix <- as.matrix(V)

  M <-
    (1 / sigma_lambda2) *
    diag(D) +
    (1 / sigma_y2) *
    crossprod(F_star)

  M_chol <- chol(M)

  FtV <- crossprod(
    F_star,
    V_matrix
  )

  temp <- backsolve(
    M_chol,
    forwardsolve(
      t(M_chol),
      FtV
    )
  )

  result <-
    V_matrix / sigma_y2 -
    F_star %*%
    temp /
    sigma_y2^2

  if (V_is_vector) {

    return(
      as.numeric(result)
    )
  }

  result
}

estimate_theta_trait_woodbury_draw <- function(
    subject_id,
    heldout_dat,
    pars_s,
    sample_theta = TRUE
) {

  D <- heldout_dat$D

  obs_i <- which(
    heldout_dat$ID ==
      subject_id
  )

  if (length(obs_i) == 0) {

    return(
      list(
        mean = rep(
          NA_real_,
          D
        ),

        covariance = matrix(
          NA_real_,
          D,
          D
        ),

        draw = rep(
          NA_real_,
          D
        )
      )
    )
  }

  F <- pars_s$F

  f0 <- F[, 1]

  F_star <- F[
    ,
    2:(D + 1),
    drop = FALSE
  ]

  # Prior theta ~ N(0, I_D)
  posterior_precision <-
    diag(D)

  posterior_rhs <-
    rep(0, D)

  for (n in obs_i) {

    j <- heldout_dat$E[n]

    k <- heldout_dat$AU[n]

    y <- heldout_dat$Y_Curves[
      ,
      n
    ]

    xi_jk <- pars_s$ksi[
      j,
      ,
      k
    ]

    B_jk <- pars_s$B[
      j,
      k,
      ,
    ]

    baseline_jk <-
      f0 +
      as.numeric(
        F_star %*%
        xi_jk
      )

    X_jk <-
      F_star %*%
      B_jk

    residual_jk <-
      y -
      baseline_jk

    Cinv_X <- apply_Cinv_woodbury(

      V = X_jk,

      F_star = F_star,

      sigma_lambda =
        pars_s$sigma_lambda,

      sigma_y =
        pars_s$sigma_y
    )

    Cinv_residual <-
      apply_Cinv_woodbury(

        V = residual_jk,

        F_star = F_star,

        sigma_lambda =
          pars_s$sigma_lambda,

        sigma_y =
          pars_s$sigma_y
      )

    posterior_precision <-
      posterior_precision +
      crossprod(
        X_jk,
        Cinv_X
      )

    posterior_rhs <-
      posterior_rhs +
      as.numeric(
        crossprod(
          X_jk,
          Cinv_residual
        )
      )
  }

  posterior_covariance <-
    solve(
      posterior_precision
    )

  posterior_mean <-
    as.numeric(
      posterior_covariance %*%
      posterior_rhs
    )

  if (sample_theta) {

    theta_chol <- chol(
      posterior_covariance
    )

    theta_draw <-
      posterior_mean +
      as.numeric(
        t(theta_chol) %*%
        rnorm(D)
      )

  } else {

    theta_draw <-
      posterior_mean
  }

  list(
    mean = posterior_mean,
    covariance =
      posterior_covariance,
    draw = theta_draw
  )
}

generate_heldout_predictions <- function(
    post,
    heldout_dat,
    test_curve_info,
    max_draws = 1000,
    c_offset = 0.01,
    sample_theta = TRUE,
    add_lambda_noise = TRUE,
    add_observation_noise = TRUE,
    seed = 123
) {

  set.seed(seed)

  S_total <- dim(post$F)[1]

  Time <- dim(post$F)[2]

  D <- dim(post$F)[3] - 1

  N_test_curves <- ncol(
    heldout_dat$Y_Curves
  )

  n_use <- min(
    max_draws,
    S_total
  )

  draw_indices <- unique(
    round(
      seq(
        1,
        S_total,
        length.out = n_use
      )
    )
  )

  n_use <- length(
    draw_indices
  )

  heldout_subject_ids <- sort(
    unique(
      heldout_dat$ID
    )
  )

  n_heldout_subjects <-
    length(
      heldout_subject_ids
    )

  # Draw x curve x time
  Y_rep_array <- array(

    NA_real_,

    dim = c(
      n_use,
      N_test_curves,
      Time
    ),

    dimnames = list(
      Draw = seq_len(n_use),
      Curve = seq_len(N_test_curves),
      Time = seq_len(Time)
    )
  )

  # Draw x subject x D
  theta_heldout_array <- array(

    NA_real_,

    dim = c(
      n_use,
      n_heldout_subjects,
      D
    ),

    dimnames = list(
      Draw = seq_len(n_use),
      Subject =
        heldout_subject_ids,
      Dimension =
        seq_len(D)
    )
  )

  for (ss in seq_along(draw_indices)) {

    s <- draw_indices[ss]

    if (ss %% 25 == 0) {

      message(
        "Processing predictive draw ",
        ss,
        " of ",
        n_use
      )
    }

    pars_s <- list(

      F = post$F[
        s,
        ,
      ],

      ksi = array(
        post$ksi[
          s,
          ,
          ,
          ,
          drop = FALSE
        ],
        dim = c(
          dim(post$ksi)[2],
          dim(post$ksi)[3],
          dim(post$ksi)[4]
        )
      ),

      B = array(
        post$array_of_matrices[
          s,
          ,
          ,
          ,
          ,
          drop = FALSE
        ],
        dim = c(
          dim(
            post$array_of_matrices
          )[2],
          dim(
            post$array_of_matrices
          )[3],
          dim(
            post$array_of_matrices
          )[4],
          dim(
            post$array_of_matrices
          )[5]
        )
      ),

      sigma_lambda =
        post$sigma_lambda[s],

      sigma_y =
        post$sigma_y[s]
    )

    F_star_s <- pars_s$F[
      ,
      2:(D + 1),
      drop = FALSE
    ]

    f0_s <- pars_s$F[, 1]

    # Estimate theta for each held-out subject
    for (ii in seq_along(
      heldout_subject_ids
    )) {

      subject_id <-
        heldout_subject_ids[ii]

      theta_result <-
        estimate_theta_trait_woodbury_draw(

          subject_id = subject_id,

          heldout_dat = heldout_dat,

          pars_s = pars_s,

          sample_theta =
            sample_theta
        )

      theta_heldout_array[
        ss,
        ii,
      ] <- theta_result$draw
    }

    # Generate held-out curves
    for (cc in seq_len(
      N_test_curves
    )) {

      subject_id <-
        test_curve_info$
        Original_Subject_ID[cc]

      subject_position <- match(
        subject_id,
        heldout_subject_ids
      )

      theta_i_s <-
        theta_heldout_array[
          ss,
          subject_position,
        ]

      j <-
        test_curve_info$
        Emotion_Index[cc]

      k <-
        test_curve_info$
        AU_Index[cc]

      xi_jk_s <-
        pars_s$ksi[
          j,
          ,
          k
        ]

      B_jk_s <-
        pars_s$B[
          j,
          k,
          ,
        ]

      lambda_mean_s <-
        xi_jk_s +
        as.numeric(
          B_jk_s %*%
          theta_i_s
        )

      if (add_lambda_noise) {

        lambda_rep_s <-
          lambda_mean_s +
          rnorm(
            D,
            mean = 0,
            sd =
              pars_s$sigma_lambda
          )

      } else {

        lambda_rep_s <-
          lambda_mean_s
      }

      fitted_curve_s <-
        f0_s +
        as.numeric(
          F_star_s %*%
          lambda_rep_s
        )

      if (add_observation_noise) {

        Y_rep_transformed_s <-
          fitted_curve_s +
          rnorm(
            Time,
            mean = 0,
            sd = pars_s$sigma_y
          )

      } else {

        Y_rep_transformed_s <-
          fitted_curve_s
      }

      Y_rep_array[
        ss,
        cc,
      ] <- inverse_AU_transform(
        Y_rep_transformed_s,
        c = c_offset
      )
    }
  }

  list(
    Y_rep_array =
      Y_rep_array,

    theta_heldout_array =
      theta_heldout_array,

    draw_indices =
      draw_indices,

    heldout_subject_ids =
      heldout_subject_ids
  )
}

calculate_predictive_intervals <- function(
    Y_rep_array,
    Y_observed,
    test_curve_info,
    fold_number
) {

  S <- dim(Y_rep_array)[1]

  N_test_curves <-
    dim(Y_rep_array)[2]

  Time <- dim(Y_rep_array)[3]

  result_list <- vector(
    mode = "list",
    length = N_test_curves
  )

  for (cc in seq_len(
    N_test_curves
  )) {

    prediction_draws <- matrix(

      Y_rep_array[
        ,
        cc,
        ,
        drop = FALSE
      ],

      nrow = S,

      ncol = Time
    )

    result_list[[cc]] <- data.frame(

      Fold = fold_number,

      Curve = cc,

      Subject =
        test_curve_info$
        Original_Subject_ID[cc],

      Group =
        test_curve_info$
        Group[cc],

      ASD_Status =
        test_curve_info$
        ASD_Status[cc],

      Emotion =
        test_curve_info$
        Emotion[cc],

      AU =
        test_curve_info$
        AU[cc],

      Time =
        seq_len(Time),

      Observed =
        Y_observed[
          ,
          cc
        ],

      Predictive_Mean =
        apply(
          prediction_draws,
          2,
          mean,
          na.rm = TRUE
        ),

      Lower_50 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.25,
          na.rm = TRUE
        ),

      Upper_50 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.75,
          na.rm = TRUE
        ),

      # Central 80% interval:
      # lower = 10th percentile
      # upper = 90th percentile
      Lower_80 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.10,
          na.rm = TRUE
        ),

      Upper_80 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.90,
          na.rm = TRUE
        ),

      Lower_95 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.025,
          na.rm = TRUE
        ),

      Upper_95 =
        apply(
          prediction_draws,
          2,
          quantile,
          probs = 0.975,
          na.rm = TRUE
        )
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

      Number_Curves =
        n_distinct(Curve),

      Number_Time_Points =
        n(),

      Observed_Mean =
        mean(
          Observed,
          na.rm = TRUE
        ),

      Predictive_Mean =
        mean(
          Predictive_Mean,
          na.rm = TRUE
        ),

      Bias =
        mean(
          Predictive_Mean -
          Observed,
          na.rm = TRUE
        ),

      Mean_Absolute_Error =
        mean(
          abs(
            Predictive_Mean -
            Observed
          ),
          na.rm = TRUE
        ),

      Coverage_50 =
        mean(
          Covered_50,
          na.rm = TRUE
        ),

      Coverage_80 =
        mean(
          Covered_80,
          na.rm = TRUE
        ),

      Coverage_95 =
        mean(
          Covered_95,
          na.rm = TRUE
        ),

      Covered_Time_Points_50 =
        sum(
          Covered_50,
          na.rm = TRUE
        ),

      Covered_Time_Points_80 =
        sum(
          Covered_80,
          na.rm = TRUE
        ),

      Covered_Time_Points_95 =
        sum(
          Covered_95,
          na.rm = TRUE
        ),

      .groups = "drop"
    ) %>%

    arrange(
      Fold,
      Subject,
      Emotion,
      AU
    )
}

process_all_heldout_folds <- function(
    fit_file_paths,
    stan_data_full,
    Emotion_names,
    AU_names,
    max_draws = 1000,
    c_offset = 0.01,
    seed = 123
) {

  all_summary_results <- vector(
    mode = "list",
    length = length(fit_file_paths)
  )

  for (fold_number in seq_along(
    fit_file_paths
  )) {

    cat(
      "\n=================================================\n"
    )

    cat(
      "Processing held-out fold:",
      fold_number,
      "\n"
    )

    cat(
      "=================================================\n"
    )

    load(
      fit_file_paths[
        fold_number
      ]
    )

    # The loaded object is named fit_D8_fold
    post_fold <- rstan::extract(

      fit_D8_fold,

      pars = c(
        "F",
        "ksi",
        "array_of_matrices",
        "sigma_lambda",
        "sigma_y",
        "alpha0",
        "alpha_lr"
      ),

      permuted = TRUE
    )

    test_curve_info <-
      create_test_curve_info(

        stan_data_full =
          stan_data_full,

        test_subjects =
          test_subjects,

        Emotion_names =
          Emotion_names,

        AU_names =
          AU_names
      )

    Y_test_transformed <-
      stan_data_full$Y_Curves[
        ,
        test_curve_info$
        Full_Curve_Index,
        drop = FALSE
      ]

    Y_test_original <-
      inverse_AU_transform(
        Y_test_transformed,
        c = c_offset
      )

    heldout_dat <- list(

      D = stan_data_full$D,

      Time =
        stan_data_full$Time,

      ID =
        test_curve_info$
        Original_Subject_ID,

      E =
        test_curve_info$
        Emotion_Index,

      AU =
        test_curve_info$
        AU_Index,

      Y_Curves =
        Y_test_transformed
    )

    predictions <-
      generate_heldout_predictions(

        post = post_fold,

        heldout_dat =
          heldout_dat,

        test_curve_info =
          test_curve_info,

        max_draws =
          max_draws,

        c_offset =
          c_offset,

        sample_theta = TRUE,

        add_lambda_noise = TRUE,

        add_observation_noise = TRUE,

        seed =
          seed + fold_number
      )

    interval_data <-
      calculate_predictive_intervals(

        Y_rep_array =
          predictions$Y_rep_array,

        Y_observed =
          Y_test_original,

        test_curve_info =
          test_curve_info,

        fold_number =
          fold_number
      )

    fold_summary <-
      summarize_subject_emotion_AU(
        interval_data
      )

    all_summary_results[[fold_number]]=fold_summary

    # Retain the fold summary in memory only. Do not export intermediate
    # pointwise, subject-level, or fold-level CSV files.

    rm(
      post_fold,
      predictions,
      interval_data,
      fold_summary,
      fit_D8_fold
    )

    gc()
  }

  bind_rows(
    all_summary_results
  )
}

# Fit all five folds and produce the two final CSVs.
# Temporary fit files are cleaned up even if an error occurs.
local({
# Fit five training models and calculate conditional held-out predictive coverage.
# Intermediate Stan fits exist only in a temporary directory.
work_dir <- tempfile("coverage_intermediates_")
dir.create(work_dir, recursive = TRUE)
on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)
fit_output_dir <- file.path(work_dir, "Stan_Fits")
dir.create(fit_output_dir, recursive = TRUE)

folds <- make_stratified_folds(stan_data_full$ASD, K = 5, seed = 123)
stan_mod_D8 <- rstan::stan_model(file = stan_file)
fit_file_paths <- fit_all_folds_D8(
  stan_data_full = stan_data_full, folds = folds,
  stan_mod = stan_mod_D8, fit_output_dir = fit_output_dir,
  iter = 45000, grad_samples = 4, eval_elbo = 200,
  output_samples = 1000, seed = 123
)

all_fold_subject_emotion_AU_results <- process_all_heldout_folds(
  fit_file_paths = fit_file_paths,
  stan_data_full = stan_data_full,
  Emotion_names = Emotion_names,
  AU_names = AU_names,
  max_draws = 1000, c_offset = 0.01,
  seed = 123
)

# Group x emotion x AU: pooled time-point coverage
# Table2_Group_Emotion_AU_Pointwise_Predictive_Coverage.csv calculation.
coverage_by_cell <- all_fold_subject_emotion_AU_results %>%
  group_by(Group, Emotion, AU) %>%
  summarise(
    Pooled_Coverage_50 = sum(Covered_Time_Points_50) / sum(Number_Time_Points),
    Pooled_Coverage_80 = sum(Covered_Time_Points_80) / sum(Number_Time_Points),
    Pooled_Coverage_95 = sum(Covered_Time_Points_95) / sum(Number_Time_Points),
    .groups = "drop"
  )



# TABLE 1: mean and sample SD across 68 emotion-AU cells, in percent.

fmt <- function(x) sprintf("%.1f", x)
fmt_mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x) * 100, sd(x) * 100)
overall <- coverage_by_cell %>%
  group_by(Group) %>%
  summarise(
    `50% PI Coverage, % (SD)` = fmt_mean_sd(Pooled_Coverage_50),
    `80% PI Coverage, % (SD)` = fmt_mean_sd(Pooled_Coverage_80),
    `95% PI Coverage, % (SD)` = fmt_mean_sd(Pooled_Coverage_95),
    .groups = "drop"
  ) %>%
  arrange(match(Group, c("ASD", "NT")))

# TABLE 2: Each entry is a pooled time-point coverage percent.
detailed_long <- coverage_by_cell %>%
  mutate(Emotion = factor(Emotion, levels = Emotion_names),
         Group = factor(Group, levels = c("ASD", "NT")),
         Coverage = fmt(100 * Pooled_Coverage_95),
         Column = paste(as.character(Emotion), as.character(Group), sep = "_")) %>%
  select(AU, Column, Coverage)

detailed <- detailed_long %>%
  pivot_wider(names_from = Column, values_from = Coverage) %>%
  arrange(match(AU, AU_names)) %>%
  select(AU, Angry_ASD, Angry_NT, Happy_ASD, Happy_NT,
         Sad_ASD, Sad_NT, Surprised_ASD, Surprised_NT)

file_overall <- file.path(output_dir, "Table1_Overall_Group_Coverage_68_Emotion_AU.csv")
file_detailed <- file.path(output_dir, "Table2_Emotion_AU_95_Coverage.csv")
write.csv(overall, file_overall, row.names = FALSE, na = "")
write.csv(detailed, file_detailed, row.names = FALSE, na = "")
cat("\nSaved exactly two final CSV tables:\n", file_overall,
    "\n", file_detailed, "\n")
print(overall)

}) 
