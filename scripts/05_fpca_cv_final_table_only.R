# ============================================================================
# 05_fpca_cv.R — FPCA-based comparator classifiers: five-fold cross-validation
# ============================================================================
# PURPOSE
# Compare five classifiers using the supplied imputed FPCA-score dataset to
# distinguish autism spectrum disorder (ASD = 1) from neurotypical (NT = 0)
# participants. This is a comparator analysis for the Bayesian functional model.
#
# ANALYSIS WORKFLOW
# 1. Read the imputed predictor dataset and diagnostic labels.
# 2. Create five stratified, participant-level folds (random seed = 123).
# 3. Standardize predictors separately in each fold using training data only.
# 4. Fit LASSO, ridge, elastic-net logistic regression, radial-kernel SVM,
#    and random forest models to each training fold.
# 5. Predict held-out ASD probabilities and calculate fold-level AUC,
#    accuracy, sensitivity, specificity, and balanced accuracy.
# 6. Summarize performance as the mean (SD) across the five folds, and
#    summarize held-out ASD probabilities separately for NT and ASD groups.
# 7. Export only the final publication table (performance and group probabilities).
#
# INPUT (run this script from the GitHub repository root)
#   data/real/imputed_matrix.csv
#   Required columns: ASD, Subject_ID, and numeric predictor columns.
#
# OUTPUT DIRECTORY (created automatically)
#   results/Main_Tables/FPCA_cv_test/
# OUTPUT FILES
#   FPCA_CV_publication_table_final.csv — performance + group probabilities
#
# REPRODUCE
#   source("scripts/05_fpca_cv.R")
#
# NOTES
# - This script performs one stratified five-fold CV run, not repeated CV.
# - Input FPCA features are loaded as precomputed; their derivation and any
#   preprocessing performed before this script are not reproduced here.
# - To compare exactly the same participant folds with the Bayesian analysis,
#   confirm that dataset row order and diagnostic labels align between scripts.
# - Intermediate predictions and fold metrics are calculated in memory only;
#   no intermediate tables or fitted model objects are saved.
# ============================================================================

#============================================================
# Load imputed FPCA dataset
#============================================================
out_dir <- file.path("results", "Main_Tables", "FPCA_cv_test")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

imputed_matix=read.csv(file.path("data", "real", "imputed_matrix.csv"))



#============================================================
# FPCA + Machine Learning classifiers
#============================================================

library(glmnet)
library(e1071)
library(randomForest)
library(pROC)
library(dplyr)

#============================================================
# 1. Data
#============================================================

# Your FPCA score dataset
# imputed_matix

dat <- imputed_matix

# Outcome
y <- dat$ASD

# Subject IDs
subject_ids <- dat$Subject_ID

# Predictors
X <- dat %>%
  dplyr::select(-ASD, -Subject_ID)

X <- as.matrix(X)

#============================================================
# Check predictor scales
#============================================================

X <- imputed_matix %>%
  dplyr::select(-ASD, -Subject_ID)

# Standard deviations
sd_vals <- apply(X, 2, sd, na.rm = TRUE)

summary(sd_vals)

sort(sd_vals)[1:10]      # smallest SDs
sort(sd_vals, decreasing = TRUE)[1:10]  # largest SDs

(a=max(sd_vals) / min(sd_vals[sd_vals > 0]))




#============================================================
# 2. Use SAME folds from Bayesian analysis
#============================================================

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

folds <- make_stratified_folds(
  y = y,
  K = 5,
  seed = 123
)



#============================================================
# 3. Metric function
#============================================================

compute_fold_metrics <- function(y_true,
                                 prob,
                                 threshold = 0.5) {

  roc_obj <- roc(
    response = y_true,
    predictor = prob,
    quiet = TRUE,
    direction = "<"
  )

  auc_val <- as.numeric(auc(roc_obj))

  pred_class <- ifelse(prob >= threshold, 1, 0)

  TP <- sum(pred_class == 1 & y_true == 1)
  TN <- sum(pred_class == 0 & y_true == 0)
  FP <- sum(pred_class == 1 & y_true == 0)
  FN <- sum(pred_class == 0 & y_true == 1)

  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  accuracy <- mean(pred_class == y_true)

  bal_acc <- (sensitivity + specificity) / 2

  data.frame(
    AUC = auc_val,
    Accuracy = accuracy,
    Sensitivity = sensitivity,
    Specificity = specificity,
    Balanced_Accuracy = bal_acc
  )
}

#============================================================
# 4. Storage
#============================================================

all_predictions <- list()
all_metrics <- list()

#============================================================
# 5. Fold loop
#============================================================

for (kk in seq_along(folds)) {

  cat("\n====================================\n")
  cat("FPCA Fold", kk, "of", length(folds), "\n")
  cat("====================================\n")

  test_subjects  <- folds[[kk]]
  train_subjects <- setdiff(seq_len(length(y)), test_subjects)

  #----------------------------------------------------------
  # Train/test split
  #----------------------------------------------------------

  X_train <- X[train_subjects, , drop = FALSE]
  X_test  <- X[test_subjects, , drop = FALSE]

  y_train <- y[train_subjects]
  y_test  <- y[test_subjects]

  #----------------------------------------------------------
  # Standardize using TRAINING ONLY
  #----------------------------------------------------------

  mu <- apply(X_train, 2, mean)
  sdv <- apply(X_train, 2, sd)

  sdv[sdv == 0] <- 1

  X_train_sc <- scale(
    X_train,
    center = mu,
    scale = sdv
  )

  X_test_sc <- scale(
    X_test,
    center = mu,
    scale = sdv
  )

  #==========================================================
  # 5A. LASSO
  #==========================================================

  fit_lasso <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "binomial",
    alpha = 1
  )

  prob_lasso <- as.numeric(
    predict(
      fit_lasso,
      newx = X_test_sc,
      s = "lambda.min",
      type = "response"
    )
  )

  #==========================================================
  # 5B. Ridge
  #==========================================================

  fit_ridge <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "binomial",
    alpha = 0
  )

  prob_ridge <- as.numeric(
    predict(
      fit_ridge,
      newx = X_test_sc,
      s = "lambda.min",
      type = "response"
    )
  )

  #==========================================================
  # 5C. Elastic Net
  #==========================================================

  fit_enet <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "binomial",
    alpha = 0.5
  )

  prob_enet <- as.numeric(
    predict(
      fit_enet,
      newx = X_test_sc,
      s = "lambda.min",
      type = "response"
    )
  )

  #==========================================================
  # 5D. SVM
  #==========================================================

  fit_svm <- svm(
    x = X_train_sc,
    y = as.factor(y_train),
    kernel = "radial",
    probability = TRUE
  )

  pred_svm <- predict(
    fit_svm,
    X_test_sc,
    probability = TRUE
  )

  prob_svm <- attr(
    pred_svm,
    "probabilities"
  )[, "1"]

  #==========================================================
  # 5E. Random Forest
  #==========================================================

  fit_rf <- randomForest(
    x = X_train_sc,
    y = as.factor(y_train),
    ntree = 500
  )

  prob_rf <- predict(
    fit_rf,
    X_test_sc,
    type = "prob"
  )[, "1"]

  #==========================================================
  # Prediction data frames
  #==========================================================

  pred_fold <- rbind(

    data.frame(
      fold = kk,
      subject_id = subject_ids[test_subjects],
      y_true = y_test,
      prob = prob_lasso,
      Model = "LASSO"
    ),

    data.frame(
      fold = kk,
      subject_id = subject_ids[test_subjects],
      y_true = y_test,
      prob = prob_ridge,
      Model = "Ridge"
    ),

    data.frame(
      fold = kk,
      subject_id = subject_ids[test_subjects],
      y_true = y_test,
      prob = prob_enet,
      Model = "Elastic Net"
    ),

    data.frame(
      fold = kk,
      subject_id = subject_ids[test_subjects],
      y_true = y_test,
      prob = prob_svm,
      Model = "SVM"
    ),

    data.frame(
      fold = kk,
      subject_id = subject_ids[test_subjects],
      y_true = y_test,
      prob = prob_rf,
      Model = "Random Forest"
    )
  )

  all_predictions[[kk]] <- pred_fold

  #==========================================================
  # Fold metrics
  #==========================================================

  fold_metrics <- pred_fold %>%
    group_by(Model) %>%
    group_modify(~ compute_fold_metrics(
      y_true = .x$y_true,
      prob = .x$prob
    )) %>%
    mutate(fold = kk)

  all_metrics[[kk]] <- fold_metrics
}

#============================================================
# 6. Combine all folds
#============================================================

cv_predictions <- bind_rows(all_predictions)

cv_metrics <- bind_rows(all_metrics)

#============================================================
# 7. Final repeated-CV summary
#============================================================

summary_table <- cv_metrics %>%
  group_by(Model) %>%
  summarise(

    AUC_mean = mean(AUC),
    AUC_sd = sd(AUC),

    Accuracy_mean = mean(Accuracy),
    Accuracy_sd = sd(Accuracy),

    Sensitivity_mean = mean(Sensitivity),
    Sensitivity_sd = sd(Sensitivity),

    Specificity_mean = mean(Specificity),
    Specificity_sd = sd(Specificity),

    Balanced_Accuracy_mean = mean(Balanced_Accuracy),
    Balanced_Accuracy_sd = sd(Balanced_Accuracy),

    .groups = "drop"
  )

#============================================================
# 8. Publication table
#============================================================

fmt <- function(m, s) {
  sprintf("%.3f (%.3f)", m, s)
}

publication_table <- data.frame(

  Model = summary_table$Model,

  AUC = fmt(
    summary_table$AUC_mean,
    summary_table$AUC_sd
  ),

  Accuracy = fmt(
    summary_table$Accuracy_mean,
    summary_table$Accuracy_sd
  ),

  Sensitivity = fmt(
    summary_table$Sensitivity_mean,
    summary_table$Sensitivity_sd
  ),

  Specificity = fmt(
    summary_table$Specificity_mean,
    summary_table$Specificity_sd
  ),

  Balanced_Accuracy = fmt(
    summary_table$Balanced_Accuracy_mean,
    summary_table$Balanced_Accuracy_sd
  )
)

print(publication_table)

#============================================================
# Mean ASD probabilities for competing methods
#============================================================

library(dplyr)
library(tidyr)

#------------------------------------------------------------
# Function
#------------------------------------------------------------

compute_probability_summary <- function(df) {

  df %>%
    mutate(
      Group = ifelse(y_true == 1, "ASD", "NT")
    ) %>%
    group_by(Model, Group) %>%
    summarise(
      Mean_Prob = mean(prob, na.rm = TRUE),
      SD_Prob   = sd(prob, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Probability = sprintf(
        "%.3f (%.3f)",
        Mean_Prob,
        SD_Prob
      )
    ) %>%
    select(Model, Group, Probability)
}

#------------------------------------------------------------
# Compute summaries
#------------------------------------------------------------

competitor_prob_summary <-
  compute_probability_summary(cv_predictions)

print(competitor_prob_summary)

#------------------------------------------------------------
# Wide format
#------------------------------------------------------------

competitor_prob_summary_wide <-
  competitor_prob_summary %>%
  pivot_wider(
    names_from = Group,
    values_from = Probability
  ) %>%
  rename(
    `Mean ASD Probability (NT)` = NT,
    `Mean ASD Probability (ASD)` = ASD
  )

print(competitor_prob_summary_wide)

#------------------------------------------------------------
# Merge into publication table
#------------------------------------------------------------

publication_table_final <-
  publication_table %>%
  left_join(
    competitor_prob_summary_wide,
    by = "Model"
  )

print(publication_table_final)
#============================================================
# 9. Save the final publication table only
#============================================================
write.csv(
  publication_table_final,
  file.path(out_dir, "FPCA_CV_publication_table_final.csv"),
  row.names = FALSE
)
