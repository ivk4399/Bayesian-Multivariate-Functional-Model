# 03 Main Model Tables

# Run from repository root. Outputs are written to results/.

library(rstan)
library(pROC)
library(rstan)
library(pROC)
library(dplyr)
library(tidyr)
library(knitr)
library(kableExtra)


#Define Aus names:
AU_names <- c("AU01","AU02","AU04","AU05","AU06","AU07","AU09",
              "AU10","AU12","AU14","AU15","AU17","AU20","AU23",
              "AU25","AU26","AU45")

# Download transformed data (change file path if needed)

file_path_data_AU_all <- file.path("data", "real", "Data_all.RData")
load(file_path_data_AU_all)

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


#============================================================
# MAIN TABLE 3 FOR RESULTS SECTION: Training Data
#============================================================


#============================================================
# 1. Helper: rebuild stan data for any D
#============================================================

make_stan_data_D <- function(full_parsed, AU_names, D) {

  list(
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
}

#============================================================
# 2. Optional: fit models for D = 3, 5, 8, and 10
#============================================================

stan_mod <- rstan::stan_model("STAN_file.stan")
#
stan_data_D3 <- make_stan_data_D(full_parsed, AU_names, D = 3)
stan_data_D5 <- make_stan_data_D(full_parsed, AU_names, D = 5)
stan_data_D8 <- make_stan_data_D(full_parsed, AU_names, D = 8)
stan_data_D10 <- make_stan_data_D(full_parsed, AU_names, D = 10)
#

 fit_D3 <- rstan::vb(stan_mod, data = stan_data_D3,
                     algorithm = "meanfield",
                     iter = 45000,
                     grad_samples = 2,
                     eval_elbo = 100,
                     output_samples = 1000,
                     seed = 125)
 
 #Change "file" directory if needed:
 save(fit_D3, file = file.path("results", "fit_D3.RData"))


 fit_D5 <- rstan::vb(stan_mod, data = stan_data_D5,
                     algorithm = "meanfield",
                     iter = 45000,
                     grad_samples = 2,
                     eval_elbo = 100,
                     output_samples = 1000,
                     seed = 125)
 
 #Change "file" directory if needed:
 save(fit_D5, file = file.path("results", "fit_D5.RData"))

 fit_D8 <- rstan::vb(stan_mod, data = stan_data_D8,
                     algorithm = "meanfield",
                     iter = 45000,
                     grad_samples = 2,
                     eval_elbo = 100,
                     output_samples = 1000,
                     seed = 128)
 
save(fit_D8, file = file.path("results", "fit_D8.RData"))

 fit_D10 <- rstan::vb(stan_mod, data = stan_data_D10,
                     algorithm = "meanfield",
                     iter = 45000,
                     grad_samples = 2,
                     eval_elbo = 100,
                     output_samples = 1000,
                     seed = 128)
 
save(fit_D10, file = file.path("results", "fit_D10.RData"))

#save(fit_D3, file = "fit_D3.RData")
#save(fit_D5, file = "fit_D5.RData")
#save(fit_D8, file = "fit_D8.RData")
#save(fit_D10, file = "fit_D10.RData")

#============================================================
# IMPORTANT:
# If you already fitted the models, just create this list:
# Example for D3, D5, D8, D10
#============================================================

fit_list <- list(
  D3 = fit_D3,
  D5 = fit_D5,
  D8 = fit_D8,
  D10 = fit_D10
)

stan_data_list <- list(
  D3 = make_stan_data_D(full_parsed, AU_names, D = 3),
  D5 = make_stan_data_D(full_parsed, AU_names, D = 5),
  D8 = make_stan_data_D(full_parsed, AU_names, D = 8),
  D10 = make_stan_data_D(full_parsed, AU_names, D = 10)
)

#============================================================
# 3. Helper functions
#============================================================

summarize_draws <- function(x) {
  data.frame(
    Mean = mean(x, na.rm = TRUE),
    SD = sd(x, na.rm = TRUE),
    Q2.5 = quantile(x, 0.025, na.rm = TRUE),
    Q97.5 = quantile(x, 0.975, na.rm = TRUE)
  )
}

format_mean_sd <- function(mean, sd, digits = 3) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean, sd)
}

format_ci <- function(mean, low, high, digits = 3) {
  sprintf(
    paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
    mean, low, high
  )
}

#============================================================
# Extract theta_i from your Stan model
# Stan: array[I] vector[D] theta_i;
# R: post$theta_i has dimension S x I x D
#============================================================

get_theta_draws <- function(post, stan_data) {

  if (!("theta_i" %in% names(post))) {
    stop("theta_i was not found in posterior draws.")
  }

  theta <- post$theta_i

  if (length(dim(theta)) != 3) {
    stop("post$theta_i should have dimension: iterations x subjects x D.")
  }

  theta
}
#============================================================
# Compute posterior ASD probabilities
# Uses generated quantity p_asd from Stan
#============================================================

compute_posterior_probabilities <- function(post, stan_data) {

  if (!("p_asd" %in% names(post))) {
    stop("p_asd was not found. Make sure p_asd is in generated quantities.")
  }

  prob_draws <- post$p_asd

  prob_mean <- colMeans(prob_draws, na.rm = TRUE)

  data.frame(
    Subject = seq_len(stan_data$I),
    ASD = stan_data$ASD,
    Group = ifelse(stan_data$ASD == 1, "ASD", "NT"),
    Prob_ASD = prob_mean,
    Prob_L95 = apply(prob_draws, 2, quantile, probs = 0.025, na.rm = TRUE),
    Prob_U95 = apply(prob_draws, 2, quantile, probs = 0.975, na.rm = TRUE)
  )
}



#============================================================
# Helper functions
#============================================================

summarize_draws <- function(x) {
  data.frame(
    Mean = mean(x, na.rm = TRUE),
    SD = sd(x, na.rm = TRUE),
    Q2.5 = quantile(x, 0.025, na.rm = TRUE),
    Q97.5 = quantile(x, 0.975, na.rm = TRUE)
  )
}

format_ci <- function(mean, low, high, digits = 3) {
  sprintf(
    paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
    mean, low, high
  )
}

#============================================================
# TABLE S3: Posterior summaries of logistic coefficients
#============================================================

make_table1_alpha <- function(fit_list) {

  out <- list()

  for (nm in names(fit_list)) {

    post <- rstan::extract(fit_list[[nm]])

    D <- dim(post$alpha_lr)[2]

    tab_d <- data.frame()

    tmp0 <- summarize_draws(post$alpha0)

    tab_d <- rbind(
      tab_d,
      data.frame(
        Dimension = nm,
        Parameter = "$\\alpha_0$",
        Mean = tmp0$Mean,
        SD = tmp0$SD,
        CI_95 = format_ci(tmp0$Mean, tmp0$Q2.5, tmp0$Q97.5)
      )
    )

    for (d in seq_len(D)) {

      tmp <- summarize_draws(post$alpha_lr[, d])

      tab_d <- rbind(
        tab_d,
        data.frame(
          Dimension = nm,
          Parameter = paste0("$\\alpha_", d, "$"),
          Mean = tmp$Mean,
          SD = tmp$SD,
          CI_95 = format_ci(tmp$Mean, tmp$Q2.5, tmp$Q97.5)
        )
      )
    }

    out[[nm]] <- tab_d
  }

  dplyr::bind_rows(out)
}

table1_alpha <- make_table1_alpha(fit_list)

print(table1_alpha)

#Change out_dir if needed:
out_dir=file.path("results", "Main_Tables")

write.csv(
  table1_alpha,
  file.path(out_dir, "Table1_Logistic_Coefficients.csv"),
  row.names = FALSE
)



#============================================================
# TABLE : Posterior ASD probability summaries by group
#============================================================

make_table2_prob_summary <- function(fit_list, stan_data_list) {

  out <- list()

  for (nm in names(fit_list)) {

    post <- rstan::extract(fit_list[[nm]])
    prob_df <- compute_posterior_probabilities(post, stan_data_list[[nm]])

    tab_d <- prob_df %>%
      group_by(Group) %>%
      summarise(
        Mean = mean(Prob_ASD, na.rm = TRUE),
        SD = sd(Prob_ASD, na.rm = TRUE),
        Median = median(Prob_ASD, na.rm = TRUE),
        Q1 = quantile(Prob_ASD, 0.25, na.rm = TRUE),
        Q3 = quantile(Prob_ASD, 0.75, na.rm = TRUE),
        Min = min(Prob_ASD, na.rm = TRUE),
        Max = max(Prob_ASD, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(Dimension = nm) %>%
      select(Dimension, Group, everything())

    out[[nm]] <- tab_d
  }

  bind_rows(out)
}

table2_prob <- make_table2_prob_summary(fit_list, stan_data_list)

write.csv(
  table2_prob,
  file.path(out_dir, "Table2_Posterior_ASD_Probability_Summary.csv"),
  row.names = FALSE
)



#============================================================
# TABLE: Gram matrix diagnostics
#============================================================

make_gram_summary <- function(fit, D_label) {

  post <- rstan::extract(fit)

  F_draws <- post$F
  S <- dim(F_draws)[1]
  D_plus_1 <- dim(F_draws)[3]
  D <- D_plus_1 - 1

  gram_array <- array(NA_real_, dim = c(S, D, D))

  for (s in seq_len(S)) {
    F_star_s <- F_draws[s, , 2:(D + 1), drop = FALSE]
    F_star_s <- matrix(F_star_s, ncol = D)
    gram_array[s, , ] <- crossprod(F_star_s)
  }

  gram_mean <- apply(gram_array, c(2, 3), mean, na.rm = TRUE)

  diag_dev <- abs(diag(gram_mean) - 1)

  off_diag_vals <- gram_mean[row(gram_mean) != col(gram_mean)]

  diagnostic <- data.frame(
    Dimension = D_label,
    Mean_Diagonal = mean(diag(gram_mean)),
    Mean_Abs_Diagonal_Deviation = mean(diag_dev),
    Max_Abs_Diagonal_Deviation = max(diag_dev),
    Mean_Abs_Off_Diagonal = mean(abs(off_diag_vals)),
    Max_Abs_Off_Diagonal = max(abs(off_diag_vals))
  )

  gram_long <- as.data.frame(gram_mean)
  colnames(gram_long) <- paste0("F", seq_len(D))
  gram_long <- cbind(Row = paste0("F", seq_len(D)), gram_long)

  list(
    gram_mean = gram_mean,
    gram_table = gram_long,
    diagnostic = diagnostic
  )
}

gram_results <- lapply(names(fit_list), function(nm) {
  make_gram_summary(fit_list[[nm]], nm)
})
names(gram_results) <- names(fit_list)

table3_diag <- bind_rows(lapply(gram_results, function(x) x$diagnostic))

write.csv(
  table3_diag,
  file.path(out_dir, "Table3_Gram_Diagnostics.csv"),
  row.names = FALSE
)



#============================================================
# Classification performance table:
# Example: compares fit_D3 vs fit_D5 vs fit_D8
#============================================================

library(rstan)
library(pROC)
library(dplyr)
library(knitr)
library(kableExtra)

#------------------------------------------------------------
# Function to compute classification metrics
#------------------------------------------------------------

compute_classification_metrics <- function(prob, y_true,
                                           threshold = 0.5) {

  roc_obj <- pROC::roc(y_true, prob, quiet = TRUE)

  auc_val <- as.numeric(pROC::auc(roc_obj))

  pred_class <- ifelse(prob >= threshold, 1, 0)

  TP <- sum(pred_class == 1 & y_true == 1)
  TN <- sum(pred_class == 0 & y_true == 0)
  FP <- sum(pred_class == 1 & y_true == 0)
  FN <- sum(pred_class == 0 & y_true == 1)

  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  accuracy <- (TP + TN) / length(y_true)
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
# Extract posterior ASD probabilities
#------------------------------------------------------------

extract_probabilities <- function(fit, stan_data) {

  post <- rstan::extract(fit)

  prob_mean <- colMeans(post$p_asd)

  data.frame(
    prob = prob_mean,
    y_true = stan_data$ASD
  )
}

#------------------------------------------------------------
# Build comparison table
#------------------------------------------------------------

make_classification_table <- function(fit_list,
                                      stan_data_list,
                                      threshold = 0.5) {

  out <- list()

  for (nm in names(fit_list)) {

    prob_df <- extract_probabilities(
      fit = fit_list[[nm]],
      stan_data = stan_data_list[[nm]]
    )

    metrics <- compute_classification_metrics(
      prob = prob_df$prob,
      y_true = prob_df$y_true,
      threshold = threshold
    )

    metrics$Dimension <- nm

    out[[nm]] <- metrics
  }

  bind_rows(out) %>%
    select(Dimension,
           AUC,
           Accuracy,
           Sensitivity,
           Specificity,
           Balanced_Accuracy)
}

#------------------------------------------------------------
# Create table
#------------------------------------------------------------

classification_table <- make_classification_table(
  fit_list = fit_list,
  stan_data_list = stan_data_list,
  threshold = 0.5
)

print(classification_table)

#------------------------------------------------------------
# Export CSV
#------------------------------------------------------------
out_dir=file.path("results", "Main_Tables")

write.csv(
  classification_table,
  file.path(out_dir,
            "Classification_Performance_D3_D5_D8.csv"),
  row.names = FALSE
)


