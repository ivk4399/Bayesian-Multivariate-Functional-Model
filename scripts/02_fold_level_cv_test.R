# =============================================================================
# 02_fold_level_cv_test1.R
# Five-Fold Cross-Validation of the Bayesian Multivariate Functional Model
# =============================================================================
# PURPOSE
# Evaluate held-out ASD versus neurotypical (NT) classification using a
# Bayesian multivariate functional model with D = 8 latent dimensions.
# The analysis uses 55 participants (21 ASD and 34 NT), facial Action Unit
# trajectories for 17 AUs, four emotions, and 232 time points per curve.
#
# ANALYSIS WORKFLOW
# 1. Load transformed facial AU trajectories and construct Stan inputs.
# 2. Create five stratified, subject-level folds (seed = 123), ensuring that
#    each participant is held out once and that diagnostic groups are
#    represented in each fold.
# 3. Fit the Stan model independently to each training fold using mean-field
#    automatic differentiation variational inference (ADVI).
# 4. For each held-out participant, estimate latent subject traits from their
#    observed AU trajectories, conditional on the training-fold fit, using
#    posterior draws and a Woodbury-based covariance calculation.
# 5. Calculate posterior ASD probabilities for held-out participants.
# 6. Summarize fold-specific AUC, accuracy, sensitivity, specificity, and
#    balanced accuracy at a classification threshold of 0.5.
# 7. Summarize group-specific posterior ASD probabilities and logistic
#    regression coefficients; export the extended cross-validation table.
#
# INPUTS (paths relative to repository root)
#   data/real/Data_all.RData  - transformed AU trajectories
#   stan/STAN_file.stan      - Bayesian model specification
#
# OUTPUTS (generated in results/Main_Tables/CV_test/)
#   fit_fold_1.RData ... fit_fold_5.RData  - training-fold Stan fits
#   fit_file_index.RData                  - saved fold/fit index
#   pred_by_draws_fold_1.RData ... pred_by_draws_fold_5.RData
#   CV_predictions_by_draws_all_folds.RData
#   CV_Extended_Summary_Table_D8.csv     - final summary table
#
# REPRODUCIBILITY AND STORAGE
# Run from the repository root:
#   source("scripts/04_fold_level_cv_test1.R")
# The large intermediate .RData objects are generated locally and are not
# distributed through the public GitHub repository; the summary CSV may be
# shared. Fitting five Stan models can be computationally intensive.
#
# INTERPRETATION
# Classification metrics are based on held-out participants. Group-level
# probability SDs describe variation across held-out participants; coefficient
# SDs describe variation across fold-specific posterior means. 
# =============================================================================


library(rstan)
library(pROC)

AU_names <- c("AU01","AU02","AU04","AU05","AU06","AU07","AU09",
              "AU10","AU12","AU14","AU15","AU17","AU20","AU23",
              "AU25","AU26","AU45")

# Upload transformed data file: Data_all.RData
file_path_data_AU_all <- file.path("data", "real", "Data_all.RData")
load(file_path_data_AU_all)

#Define number of latent dimentions, for example, for D=8:
D=8
#-----------------------Parse your Data-------------------

parse_AU_emotion_subject <- function(Y_wide) {

  cn <- colnames(Y_wide)

  meta <- data.frame(
    colname = cn,
    AU = NA_character_,
    Emotion = NA_character_,
    Subject = NA_integer_
  )

  for (m in seq_along(cn)) {

    x <- cn[m]

    # Example: "AU01_Angry S1"
    parts <- strsplit(x, " ")[[1]]

    au_emotion <- parts[1]   # AU01_Angry
    subject    <- parts[2]   # S1

    ae <- strsplit(au_emotion, "_")[[1]]

    meta$AU[m]      <- ae[1]
    meta$Emotion[m] <- ae[2]
    meta$Subject[m] <- as.integer(gsub("S", "", subject))
  }

  AU_levels <- sort(unique(meta$AU))
  Emotion_levels <- c("Angry", "Happy", "Sad", "Surprised")

  list(
    Y_Curves = as.matrix(Y_wide),
    AU = match(meta$AU, AU_levels),
    E  = match(meta$Emotion, Emotion_levels),
    ID = meta$Subject,
    meta = meta,
    AU_names = AU_levels,
    Emotion_names = Emotion_levels
  )
}

ASD0_parsed <- parse_AU_emotion_subject(Y_tr_ASD0)
ASD_parsed  <- parse_AU_emotion_subject(Y_tr_ASD)

combine_ASD0_ASD <- function(ASD0_parsed, ASD_parsed) {

  I0 <- length(unique(ASD0_parsed$ID))  # 34
  I1 <- length(unique(ASD_parsed$ID))   # 21

  list(
    I = I0 + I1,
    N = ncol(ASD0_parsed$Y_Curves) + ncol(ASD_parsed$Y_Curves),

    Y_Curves = cbind(
      ASD0_parsed$Y_Curves,
      ASD_parsed$Y_Curves
    ),

    AU = c(
      ASD0_parsed$AU,
      ASD_parsed$AU
    ),

    E = c(
      ASD0_parsed$E,
      ASD_parsed$E
    ),

    ID = c(
      ASD0_parsed$ID,
      ASD_parsed$ID + I0
    ),

    ASD = c(
      rep(0L, I0),
      rep(1L, I1)
    )
  )
}

full_parsed <- combine_ASD0_ASD(ASD0_parsed, ASD_parsed)

#Diagnostic check:
dim(full_parsed$Y_Curves)
length(full_parsed$AU)
length(full_parsed$E)
length(full_parsed$ID)
length(full_parsed$ASD)

#Missing curves:
table(full_parsed$ASD)
table(full_parsed$ID)

#----------------------------------------------------------------
#Now convert into the exact Stan input format:

stan_data_full <- list(
  I = full_parsed$I,
  N = full_parsed$N,
  K = length(AU_names),
  J = 4,
  Time = 232,
  D = D,

  AU = as.integer(full_parsed$AU),
  E  = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),

  Y_Curves = full_parsed$Y_Curves,
  ASD = as.integer(full_parsed$ASD),

  I_T = diag(232),
  I_D = diag(D),
  O_D = rep(0, D),

  I_D_4 = 4 * diag(D),
  alpha = 0.1,
  beta = 0.1,
  shrI_D = diag(1e-4, D)
)

#----------------------------------------------------------------


#------------------------------------------------------------
# 1. Stratified 5-fold split by subject
#------------------------------------------------------------
make_stratified_folds <- function(y, K = 5, seed = 123) {
  set.seed(seed)
  folds <- vector("list", K)

  for (g in sort(unique(y))) {
    idx <- which(y == g)
    idx <- sample(idx)

    fold_id <- rep(1:K, length.out = length(idx))

    for (k in 1:K) {
      folds[[k]] <- c(folds[[k]], idx[fold_id == k])
    }
  }

  folds
}

folds <- make_stratified_folds(stan_data_full$ASD, K = 5, seed = 123)

#------------------------------------------------------------
# 2. Subset Stan data by training subjects
#------------------------------------------------------------
subset_stan_data_subjects <- function(dat, keep_subjects) {

  keep_obs <- dat$ID %in% keep_subjects
  new_ID <- match(dat$ID[keep_obs], keep_subjects)

  list(
    I = length(keep_subjects),
    N = sum(keep_obs),
    K = dat$K,
    J = dat$J,
    Time = dat$Time,
    D = dat$D,

    AU = dat$AU[keep_obs],
    E  = dat$E[keep_obs],
    ID = as.integer(new_ID),

    Y_Curves = dat$Y_Curves[, keep_obs, drop = FALSE],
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

#------------------------------------------------------------
# 3. Fit VB Stan model by fold and save each fold fit
#------------------------------------------------------------
fit_vb_by_fold_save <- function(stan_data_full,
                                folds,
                                stan_file,
                                save_dir,
                                iter = 45000,
                                grad_samples = 4,
                                eval_elbo = 200,
                                output_samples = 1000,
                                seed = 123) {

  dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)

  stan_mod <- rstan::stan_model(stan_file)

  fit_files <- character(length(folds))

  for (kk in seq_along(folds)) {

    cat("\n====================================\n")
    cat("Fitting VB model for fold", kk, "of", length(folds), "\n")
    cat("====================================\n")

    test_subjects  <- folds[[kk]]
    train_subjects <- setdiff(seq_len(stan_data_full$I), test_subjects)

    train_dat <- subset_stan_data_subjects(
      dat = stan_data_full,
      keep_subjects = train_subjects
    )

    cat("Training subjects:", length(train_subjects), "\n")
    cat("Test subjects:", length(test_subjects), "\n")
    cat("Training curves:", train_dat$N, "\n")

    fit_kk <- rstan::vb(
      stan_mod,
      data = train_dat,
      algorithm = "meanfield",
      iter = iter,
      grad_samples = grad_samples,
      eval_elbo = eval_elbo,
      output_samples = output_samples,
      seed = seed + kk
    )

    fit_file <- file.path(save_dir, paste0("fit_fold_", kk, ".RData"))

    save(
      fit_kk,
      train_dat,
      train_subjects,
      test_subjects,
      kk,
      file = fit_file
    )

    fit_files[kk] <- fit_file

    cat("Saved:", fit_file, "\n")
  }

  save(
    fit_files,
    folds,
    file = file.path(save_dir, "fit_file_index.RData")
  )

  invisible(fit_files)
}

#Change directory if needed


save_dir <- file.path("results", "Main_Tables", "CV_test")

dir.create(
  save_dir,
  showWarnings = FALSE,
  recursive = TRUE
)



fit_files <- fit_vb_by_fold_save(
  stan_data_full = stan_data_full,
  folds = folds,
  stan_file = file.path("stan", "STAN_file.stan"),
  save_dir = save_dir,
  iter = 45000,
  grad_samples = 4,
  eval_elbo = 200,
  output_samples = 1000,
  seed = 123
)



#------------------------------------------------------------
# 4. Estimate theta_i for one posterior draw using Woodbury
#------------------------------------------------------------
estimate_theta_trait_woodbury_draw <- function(subject_id, full_dat, pars_s) {

  D <- full_dat$D
  Time <- full_dat$Time

  obs_i <- which(full_dat$ID == subject_id)

  if (length(obs_i) == 0) {
    return(rep(NA_real_, D))
  }

  F <- pars_s$F
  f0 <- F[, 1]
  F_star <- F[, 2:(D + 1), drop = FALSE]

  sigma_lambda2 <- pars_s$sigma_lambda^2
  sigma_y2      <- pars_s$sigma_y^2

  M <- (1 / sigma_lambda2) * diag(D) +
    (1 / sigma_y2) * crossprod(F_star)

  M_chol <- chol(M)

  apply_Cinv <- function(V) {

    V_mat <- as.matrix(V)

    FtV <- crossprod(F_star, V_mat)

    temp <- backsolve(
      M_chol,
      forwardsolve(t(M_chol), FtV)
    )

    out <- V_mat / sigma_y2 -
      F_star %*% temp / (sigma_y2^2)

    if (is.vector(V)) {
      return(as.numeric(out))
    } else {
      return(out)
    }
  }

  Prec <- diag(D)
  rhs  <- rep(0, D)

  for (n in obs_i) {

    j <- full_dat$E[n]
    k <- full_dat$AU[n]

    y <- full_dat$Y_Curves[, n]

    xi_jk <- pars_s$ksi[j, , k]
    B_jk  <- pars_s$B[j, k, , ]

    a_jk  <- f0 + F_star %*% xi_jk
    BY_jk <- F_star %*% B_jk

    resid <- y - as.vector(a_jk)

    Cinv_BY    <- apply_Cinv(BY_jk)
    Cinv_resid <- apply_Cinv(resid)

    Prec <- Prec + t(BY_jk) %*% Cinv_BY
    rhs  <- rhs  + t(BY_jk) %*% Cinv_resid
  }

  theta_hat <- solve(Prec, rhs)

  as.numeric(theta_hat)
}





#------------------------------------------------------------
# 5. Predict one held-out subject using posterior draws
#------------------------------------------------------------
predict_subject_by_draws <- function(subject_id,
                                     full_dat,
                                     post,
                                     max_draws = 1000) {

  S_total <- length(post$alpha0)
  S_use <- min(max_draws, S_total)

  prob_draws <- rep(NA_real_, S_use)
  theta_draws <- matrix(NA_real_, nrow = S_use, ncol = full_dat$D)

  for (s in seq_len(S_use)) {

    pars_s <- list(
      ksi = post$ksi[s, , , ],
      B   = post$array_of_matrices[s, , , , ],
      F   = post$F[s, , ],
      sigma_lambda = post$sigma_lambda[s],
      sigma_y      = post$sigma_y[s]
    )

    theta_s <- estimate_theta_trait_woodbury_draw(
      subject_id = subject_id,
      full_dat = full_dat,
      pars_s = pars_s
    )

    theta_draws[s, ] <- theta_s

    logit_s <- post$alpha0[s] + sum(post$alpha_lr[s, ] * theta_s)

    prob_draws[s] <- plogis(logit_s)
  }

  list(
    prob_mean = mean(prob_draws, na.rm = TRUE),
    prob_median = median(prob_draws, na.rm = TRUE),
    prob_l95 = as.numeric(quantile(prob_draws, 0.025, na.rm = TRUE)),
    prob_u95 = as.numeric(quantile(prob_draws, 0.975, na.rm = TRUE)),
    theta_mean = colMeans(theta_draws, na.rm = TRUE),
    prob_draws = prob_draws,
    theta_draws = theta_draws
  )
}

#------------------------------------------------------------
# 6. Predict all folds using saved Stan fits
#------------------------------------------------------------
predict_from_saved_fold_fits_by_draws <- function(stan_data_full,
                                                  folds,
                                                  save_dir,
                                                  max_draws = 1000) {

  pred_list <- list()

  for (kk in seq_along(folds)) {

    cat("\n====================================\n")
    cat("Predicting fold", kk, "using posterior draws\n")
    cat("====================================\n")

    fit_file <- file.path(save_dir, paste0("fit_fold_", kk, ".RData"))

    if (!file.exists(fit_file)) {
      stop("File not found: ", fit_file)
    }

    load(fit_file)
    # Expected objects loaded:
    # fit_kk, train_dat, train_subjects, test_subjects

    post <- rstan::extract(fit_kk)

    fold_pred <- data.frame(
      subject_id = test_subjects,
      fold = kk,
      y_true = stan_data_full$ASD[test_subjects],
      prob_ASD_mean = NA_real_,
      prob_ASD_median = NA_real_,
      prob_ASD_l95 = NA_real_,
      prob_ASD_u95 = NA_real_,
      theta1_mean = NA_real_,
      theta2_mean = NA_real_,
      theta3_mean = NA_real_
    )

    prob_draw_list <- vector("list", length(test_subjects))
    theta_draw_list <- vector("list", length(test_subjects))

    for (m in seq_along(test_subjects)) {

      sid <- test_subjects[m]

      cat("  Subject", sid, "\n")

      pred_i <- predict_subject_by_draws(
        subject_id = sid,
        full_dat = stan_data_full,
        post = post,
        max_draws = max_draws
      )

      fold_pred$prob_ASD_mean[m]   <- pred_i$prob_mean
      fold_pred$prob_ASD_median[m] <- pred_i$prob_median
      fold_pred$prob_ASD_l95[m]    <- pred_i$prob_l95
      fold_pred$prob_ASD_u95[m]    <- pred_i$prob_u95

      fold_pred$theta1_mean[m] <- pred_i$theta_mean[1]
      fold_pred$theta2_mean[m] <- pred_i$theta_mean[2]
      fold_pred$theta3_mean[m] <- pred_i$theta_mean[3]

      prob_draw_list[[m]] <- pred_i$prob_draws
      theta_draw_list[[m]] <- pred_i$theta_draws
    }

    save(
      fold_pred,
      prob_draw_list,
      theta_draw_list,
      file = file.path(save_dir, paste0("pred_by_draws_fold_", kk, ".RData"))
    )

    pred_list[[kk]] <- fold_pred
  }

  cv_pred_by_draws <- do.call(rbind, pred_list)

  save(
    cv_pred_by_draws,
    file = file.path(save_dir, "CV_predictions_by_draws_all_folds.RData")
  )

  cv_pred_by_draws
}



cv_pred_by_draws <- predict_from_saved_fold_fits_by_draws(
  stan_data_full = stan_data_full,
  folds = folds,
  save_dir = save_dir,
  max_draws = 1000
)

list.files(save_dir)

#============================================================
# EXTENDED CV SUMMARY TABLE
# Includes:
# - Classification metrics
# - Mean posterior ASD probabilities
# - Logistic coefficients (alphas)
#============================================================

library(dplyr)
library(pROC)
library(rstan)
library(knitr)
library(kableExtra)

#------------------------------------------------------------
# 1. Classification metrics for one fold
#------------------------------------------------------------

compute_fold_metrics <- function(df,
                                 threshold = 0.5) {

  roc_obj <- roc(
    response = df$y_true,
    predictor = df$prob_ASD_mean,
    quiet = TRUE
  )

  auc_val <- as.numeric(auc(roc_obj))

  pred_class <- ifelse(df$prob_ASD_mean >= threshold, 1, 0)

  TP <- sum(pred_class == 1 & df$y_true == 1)
  TN <- sum(pred_class == 0 & df$y_true == 0)
  FP <- sum(pred_class == 1 & df$y_true == 0)
  FN <- sum(pred_class == 0 & df$y_true == 1)

  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  accuracy <- mean(pred_class == df$y_true)
  bal_acc <- (sensitivity + specificity) / 2

  data.frame(
    AUC = auc_val,
    Accuracy = accuracy,
    Sensitivity = sensitivity,
    Specificity = specificity,
    Balanced_Accuracy = bal_acc
  )
}

#------------------------------------------------------------
# 2. Compute fold-specific metrics
#------------------------------------------------------------

cv_metrics <- cv_pred_by_draws %>%
  group_by(fold) %>%
  group_modify(~ compute_fold_metrics(.x)) %>%
  ungroup()

#------------------------------------------------------------
# 3. Mean posterior probabilities by group
#------------------------------------------------------------

prob_summary <- cv_pred_by_draws %>%
  mutate(
    Group = ifelse(y_true == 1, "ASD", "NT")
  ) %>%
  group_by(Group) %>%
  summarise(
    Mean_Prob = mean(prob_ASD_mean, na.rm = TRUE),
    SD_Prob = sd(prob_ASD_mean, na.rm = TRUE),
    .groups = "drop"
  )

mean_prob_nt <- prob_summary$Mean_Prob[
  prob_summary$Group == "NT"
]

sd_prob_nt <- prob_summary$SD_Prob[
  prob_summary$Group == "NT"
]

mean_prob_asd <- prob_summary$Mean_Prob[
  prob_summary$Group == "ASD"
]

sd_prob_asd <- prob_summary$SD_Prob[
  prob_summary$Group == "ASD"
]

#------------------------------------------------------------
# 4. Extract alpha summaries across folds
#------------------------------------------------------------

extract_alpha_summary <- function(save_dir,
                                  K = 5) {

  alpha_mat <- list()

  for (k in 1:K) {

    load(file.path(save_dir,
                   paste0("fit_fold_", k, ".RData")))

    post <- rstan::extract(fit_kk)

    alpha_df <- data.frame(
      fold = k,
      alpha0 = mean(post$alpha0)
    )

    D <- ncol(post$alpha_lr)

    for (d in 1:D) {

      alpha_df[[paste0("alpha", d)]] <-
        mean(post$alpha_lr[, d])
    }

    alpha_mat[[k]] <- alpha_df
  }

  bind_rows(alpha_mat)
}

alpha_summary <- extract_alpha_summary(
  save_dir = save_dir,
  K = 5
)

#------------------------------------------------------------
# 5. Build final summary table
#------------------------------------------------------------

summary_table <- data.frame(

  Metric = c(
    "AUC",
    "Accuracy",
    "Sensitivity",
    "Specificity",
    "Balanced Accuracy",
    "Mean ASD Probability (NT)",
    "Mean ASD Probability (ASD)",
    "alpha0",
    paste0("alpha", 1:(ncol(alpha_summary)-2))
  ),

  Value = c(

    sprintf("%.3f (%.3f)",
            mean(cv_metrics$AUC),
            sd(cv_metrics$AUC)),

    sprintf("%.3f (%.3f)",
            mean(cv_metrics$Accuracy),
            sd(cv_metrics$Accuracy)),

    sprintf("%.3f (%.3f)",
            mean(cv_metrics$Sensitivity),
            sd(cv_metrics$Sensitivity)),

    sprintf("%.3f (%.3f)",
            mean(cv_metrics$Specificity),
            sd(cv_metrics$Specificity)),

    sprintf("%.3f (%.3f)",
            mean(cv_metrics$Balanced_Accuracy),
            sd(cv_metrics$Balanced_Accuracy)),

    sprintf("%.3f (%.3f)",
            mean_prob_nt,
            sd_prob_nt),

    sprintf("%.3f (%.3f)",
            mean_prob_asd,
            sd_prob_asd),

    sprintf("%.3f (%.3f)",
            mean(alpha_summary$alpha0),
            sd(alpha_summary$alpha0)),

    sapply(
      paste0("alpha", 1:(ncol(alpha_summary)-2)),
      function(v)
        sprintf("%.3f (%.3f)",
                mean(alpha_summary[[v]]),
                sd(alpha_summary[[v]]))
    )
  )
)

print(summary_table)


#------------------------------------------------------------
# 7. Save CSV
#------------------------------------------------------------

write.csv(
  summary_table,
  file.path(save_dir,
            "CV_Extended_Summary_Table_D8.csv"),
  row.names = FALSE
)


