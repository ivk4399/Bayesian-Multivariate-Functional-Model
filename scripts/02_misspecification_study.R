# 02 Misspecification Study


#============================================================
# MISSPECIFICATION STUDY
# Data generated under D_true = 3
# Same datasets fitted using D_fit = 1, 3, 5
#============================================================

library(rstan)
library(pROC)
library(splines)

#============================================================
# 0. Safe helpers for D = 1
#============================================================

make_diag_matrix <- function(x, D) {
  if (D == 1) {
    matrix(x, nrow = 1, ncol = 1)
  } else {
    x * diag(D)
  }
}

make_zero_vector <- function(D) {
  array(0, dim = D)
}

#============================================================
# 1. Transformation functions
#============================================================

c_function <- function(c, data) {
  x <- (data + c) / (5 + 2 * c)
  as.matrix(log(x / (1 - x)))
}

inv_c_function <- function(c, Y_tilde) {
  Y <- (5 + 2 * c) * plogis(Y_tilde) - c
  pmin(pmax(Y, 0), 5)
}

get_tilde_bounds <- function(c = 0.01) {
  lower_x <- c / (5 + 2 * c)
  upper_x <- (5 + c) / (5 + 2 * c)

  c(
    lower = log(lower_x / (1 - lower_x)),
    upper = log(upper_x / (1 - upper_x))
  )
}

#============================================================
# 2. Basis generation
#============================================================

rescale_to_bounds <- function(x, lower, upper) {

  rng <- range(x, na.rm = TRUE)

  if (diff(rng) == 0) {
    return(rep((lower + upper) / 2, length(x)))
  }

  lower + (x - rng[1]) * (upper - lower) / diff(rng)
}

simulate_f0_bspline <- function(Time = 232,
                                df0 = 6,
                                c_offset = 0.01,
                                upper_fraction = 0.75,
                                seed = 123) {

  set.seed(seed)

  time_grid <- seq(0, 1, length.out = Time)

  B0 <- splines::bs(
    time_grid,
    df = df0,
    degree = 3,
    intercept = TRUE
  )

  beta0 <- runif(ncol(B0), min = -1, max = 1)
  f0_raw <- as.numeric(B0 %*% beta0)

  bounds <- get_tilde_bounds(c_offset)

  lower_use <- bounds["lower"] * upper_fraction
  upper_use <- bounds["upper"] * upper_fraction

  f0 <- rescale_to_bounds(
    f0_raw,
    lower = lower_use,
    upper = upper_use
  )

  list(
    f0 = f0,
    time_grid = time_grid
  )
}

simulate_Fstar_bspline <- function(Time = 232,
                                   D = 3,
                                   dfF = 6,
                                   coef_bound = 1,
                                   normalize = TRUE,
                                   seed = 123) {

  set.seed(seed)

  time_grid <- seq(0, 1, length.out = Time)

  BF <- splines::bs(
    time_grid,
    df = dfF,
    degree = 3,
    intercept = TRUE
  )

  F_star_raw <- matrix(NA_real_, nrow = Time, ncol = D)

  for (d in seq_len(D)) {
    gamma_d <- runif(ncol(BF), min = -coef_bound, max = coef_bound)
    F_star_raw[, d] <- as.numeric(BF %*% gamma_d)
  }

  F_star <- F_star_raw

  if (normalize) {
    for (d in seq_len(D)) {
      F_star[, d] <- F_star[, d] - mean(F_star[, d])
      norm_d <- sqrt(sum(F_star[, d]^2))

      if (norm_d > 0) {
        F_star[, d] <- F_star[, d] / norm_d
      }
    }
  }

  list(
    F_star = F_star,
    time_grid = time_grid
  )
}

#============================================================
# 3. Simulate data under D_true
#============================================================

simulate_trait_dataset <- function(I,
                                   J,
                                   K,
                                   Time,
                                   D,
                                   f0,
                                   F_star,
                                   ksi,
                                   B_array,
                                   sigma_lambda,
                                   sigma_y,
                                   alpha0,
                                   alpha_lr,
                                   c_offset = 0.01,
                                   seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  theta <- matrix(rnorm(I * D), nrow = I, ncol = D)

  p_asd_true <- as.numeric(plogis(alpha0 + theta %*% alpha_lr))
  ASD <- rbinom(I, size = 1, prob = p_asd_true)

  N <- I * J * K

  Y_tilde <- matrix(NA_real_, nrow = Time, ncol = N)
  Y_original <- matrix(NA_real_, nrow = Time, ncol = N)

  AU <- integer(N)
  E  <- integer(N)
  ID <- integer(N)

  lambda_true <- matrix(NA_real_, nrow = N, ncol = D)

  col <- 1

  for (i in seq_len(I)) {
    for (j in seq_len(J)) {
      for (k in seq_len(K)) {

        if (D == 1) {
          ksi_jk <- ksi[j, 1, k]
          B_jk <- matrix(B_array[j, k, 1, 1], nrow = 1, ncol = 1)
        } else {
          ksi_jk <- ksi[j, , k]
          B_jk <- B_array[j, k, , ]
        }

        lambda_ijk <- as.numeric(
          ksi_jk + B_jk %*% theta[i, ]
        ) + rnorm(D, mean = 0, sd = sigma_lambda)

        mu_tilde <- f0 + F_star %*% lambda_ijk

        Y_tilde[, col] <- as.numeric(mu_tilde) +
          rnorm(Time, mean = 0, sd = sigma_y)

        Y_original[, col] <- inv_c_function(c_offset, Y_tilde[, col])

        AU[col] <- k
        E[col]  <- j
        ID[col] <- i
        lambda_true[col, ] <- lambda_ijk

        col <- col + 1
      }
    }
  }

  Y_tilde_for_stan <- c_function(c_offset, Y_original)

  stan_data <- list(
    I = I,
    N = N,
    K = K,
    J = J,
    Time = Time,
    D = D,
    AU = as.integer(AU),
    E  = as.integer(E),
    ID = as.integer(ID),
    Y_Curves = Y_tilde_for_stan,
    ASD = as.integer(ASD),
    I_T = diag(Time),
    I_D = make_diag_matrix(1, D),
    O_D = make_zero_vector(D),
    I_D_4 = make_diag_matrix(4, D),
    alpha = 0.1,
    beta = 0.1,
    shrI_D = make_diag_matrix(1e-4, D)
  )

  truth <- list(
    theta = theta,
    ASD = ASD,
    p_asd_true = p_asd_true,
    lambda_true = lambda_true,
    Y_original = Y_original,
    Y_tilde_for_stan = Y_tilde_for_stan
  )

  list(
    stan_data = stan_data,
    truth = truth
  )
}

#============================================================
# 4. Rebuild Stan data using D_fit
#============================================================

make_stan_data_for_fit <- function(sim_obj, D_fit) {

  old_dat <- sim_obj$stan_data

  list(
    I = old_dat$I,
    N = old_dat$N,
    K = old_dat$K,
    J = old_dat$J,
    Time = old_dat$Time,
    D = D_fit,

    AU = old_dat$AU,
    E  = old_dat$E,
    ID = old_dat$ID,

    Y_Curves = old_dat$Y_Curves,
    ASD = old_dat$ASD,

    I_T = diag(old_dat$Time),
    I_D = make_diag_matrix(1, D_fit),
    O_D = make_zero_vector(D_fit),
    I_D_4 = make_diag_matrix(4, D_fit),
    alpha = old_dat$alpha,
    beta = old_dat$beta,
    shrI_D = make_diag_matrix(1e-4, D_fit)
  )
}

#============================================================
# 5. Safe posterior extraction
#============================================================

extract_draw_parameters <- function(post, s, D) {

  ksi_s <- post$ksi[s, , , , drop = FALSE]
  ksi_s <- array(ksi_s, dim = dim(post$ksi)[-1])

  B_s <- post$array_of_matrices[s, , , , , drop = FALSE]
  B_s <- array(B_s, dim = dim(post$array_of_matrices)[-1])

  F_s <- post$F[s, , , drop = FALSE]
  F_s <- matrix(F_s, nrow = dim(post$F)[2], ncol = dim(post$F)[3])

  list(
    ksi = ksi_s,
    B = B_s,
    F = F_s,
    sigma_lambda = post$sigma_lambda[s],
    sigma_y = post$sigma_y[s]
  )
}

#============================================================
# 6. Prediction functions for proposed model
#============================================================

estimate_theta_trait_woodbury_draw <- function(subject_id, full_dat, pars_s) {

  D <- full_dat$D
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

    if (D == 1) {
      xi_jk <- as.numeric(pars_s$ksi[j, 1, k])
      B_jk  <- matrix(pars_s$B[j, k, 1, 1], nrow = 1, ncol = 1)
    } else {
      xi_jk <- as.numeric(pars_s$ksi[j, , k])
      B_jk  <- pars_s$B[j, k, , ]
    }

    a_jk  <- f0 + F_star %*% xi_jk
    BY_jk <- F_star %*% B_jk

    resid <- y - as.vector(a_jk)

    Cinv_BY    <- apply_Cinv(BY_jk)
    Cinv_resid <- apply_Cinv(resid)

    Prec <- Prec + t(BY_jk) %*% Cinv_BY
    rhs  <- rhs  + t(BY_jk) %*% Cinv_resid
  }

  as.numeric(solve(Prec, rhs))
}

predict_subject_by_draws <- function(subject_id,
                                     full_dat,
                                     post,
                                     max_draws = 300) {

  D <- full_dat$D

  S_total <- length(post$alpha0)
  S_use <- min(max_draws, S_total)

  prob_draws <- rep(NA_real_, S_use)

  for (s in seq_len(S_use)) {

    pars_s <- extract_draw_parameters(
      post = post,
      s = s,
      D = D
    )

    theta_s <- estimate_theta_trait_woodbury_draw(
      subject_id = subject_id,
      full_dat = full_dat,
      pars_s = pars_s
    )

    if (D == 1) {
      alpha_s <- as.numeric(post$alpha_lr[s])
    } else {
      alpha_s <- as.numeric(post$alpha_lr[s, ])
    }

    logit_s <- post$alpha0[s] + sum(alpha_s * theta_s)

    prob_draws[s] <- plogis(logit_s)
  }

  list(
    prob_mean = mean(prob_draws, na.rm = TRUE),
    prob_l95 = as.numeric(quantile(prob_draws, 0.025, na.rm = TRUE)),
    prob_u95 = as.numeric(quantile(prob_draws, 0.975, na.rm = TRUE))
  )
}

#============================================================
# 7. Metrics
#============================================================

compute_binary_metrics <- function(y_true, prob, threshold = 0.5) {

  y_true <- as.integer(y_true)
  prob <- as.numeric(prob)

  roc_obj <- pROC::roc(
    response = y_true,
    predictor = prob,
    quiet = TRUE,
    direction = "<"
  )

  auc_val <- as.numeric(pROC::auc(roc_obj))

  pred <- ifelse(prob >= threshold, 1L, 0L)

  tab <- table(
    factor(y_true, levels = c(0, 1)),
    factor(pred, levels = c(0, 1))
  )

  TN <- tab["0", "0"]
  FP <- tab["0", "1"]
  FN <- tab["1", "0"]
  TP <- tab["1", "1"]

  accuracy <- (TP + TN) / sum(tab)
  sensitivity <- ifelse((TP + FN) > 0, TP / (TP + FN), NA)
  specificity <- ifelse((TN + FP) > 0, TN / (TN + FP), NA)
  balanced_accuracy <- mean(c(sensitivity, specificity), na.rm = TRUE)

  data.frame(
    AUC = auc_val,
    Threshold = threshold,
    Accuracy = accuracy,
    Sensitivity = sensitivity,
    Specificity = specificity,
    Balanced_Accuracy = balanced_accuracy
  )
}

#============================================================
# 8. Simulation settings
#============================================================

set.seed(123)

R <- 20

I_train <- 55
I_test  <- 500

J <- 4
K <- 3
Time <- 232

D_true <- 3
D_fit_grid <- c(1, 3, 5)

sigma_xi <- 0.5
sigma_lambda <- 0.3
sigma_y <- 0.2

c_offset <- 0.01
alpha0 <- qlogis(21 / 55)

c_B_grid <- c(0.5)
alpha_grid <- c(0.5, 1, 2)

output_samples <- 300
max_draws <- 300

save_dir <- paste0(
  file.path("results", "Misspecification_Dtrue"),
  D_true,
  "_K",
  K
)

dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)

#============================================================
# 9. Generate true f0 and true F_star under D_true = 3
#============================================================

f0_obj <- simulate_f0_bspline(
  Time = Time,
  df0 = 6,
  c_offset = c_offset,
  upper_fraction = 0.75,
  seed = 101
)

F_obj_true <- simulate_Fstar_bspline(
  Time = Time,
  D = D_true,
  dfF = 6,
  coef_bound = 1,
  normalize = TRUE,
  seed = 102
)

f0 <- f0_obj$f0
F_star_true <- F_obj_true$F_star

stopifnot(length(f0) == Time)
stopifnot(all(dim(F_star_true) == c(Time, D_true)))

#============================================================
# 10. Compile Stan once
#============================================================

stan_file <- file.path("stan", "STAN_file.stan")
if (!file.exists(stan_file)) stop("Stan model not found: ", stan_file)
stan_mod <- rstan::stan_model(file = "stan/STAN_file.stan")

#============================================================
# 11. Storage
#============================================================

results_all <- data.frame(
  method = character(),
  scenario = integer(),
  rep = integer(),
  D_true = integer(),
  D_fit = integer(),
  c_B = numeric(),
  alpha_strength = numeric(),
  AUC = numeric(),
  Threshold = numeric(),
  Accuracy = numeric(),
  Sensitivity = numeric(),
  Specificity = numeric(),
  Balanced_Accuracy = numeric()
)

prob_all <- list()
scenario_id <- 1

#============================================================
# 12. Misspecification simulation loop
#============================================================

for (c_B_val in c_B_grid) {
  for (alpha_val in alpha_grid) {

    cat("\n##################################################\n")
    cat("Scenario", scenario_id, "\n")
    cat("D_true =", D_true, "\n")
    cat("c_B =", c_B_val, "| alpha_strength =", alpha_val, "\n")
    cat("##################################################\n")

    alpha_lr_true <- rep(0, D_true)
    alpha_lr_true[1] <- alpha_val

    set.seed(5000 + scenario_id)

    # True ksi under D_true = 3
    ksi_true <- array(NA_real_, dim = c(J, D_true, K))

    for (j in seq_len(J)) {
      for (k in seq_len(K)) {
        ksi_true[j, , k] <- rnorm(D_true, mean = 0, sd = sigma_xi)
      }
    }

    # True B array under D_true = 3
    B_array_true <- array(NA_real_, dim = c(J, K, D_true, D_true))

    for (j in seq_len(J)) {
      for (k in seq_len(K)) {
        B_array_true[j, k, , ] <- matrix(
          sample(c(-1, 0, 1), D_true * D_true, replace = TRUE),
          nrow = D_true,
          ncol = D_true
        ) * c_B_val
      }
    }

    # Shared test dataset generated once under D_true = 3
    test_sim_true <- simulate_trait_dataset(
      I = I_test,
      J = J,
      K = K,
      Time = Time,
      D = D_true,
      f0 = f0,
      F_star = F_star_true,
      ksi = ksi_true,
      B_array = B_array_true,
      sigma_lambda = sigma_lambda,
      sigma_y = sigma_y,
      alpha0 = alpha0,
      alpha_lr = alpha_lr_true,
      c_offset = c_offset,
      seed = 999 + scenario_id
    )

    cat("Test ASD count:", sum(test_sim_true$stan_data$ASD),
        "of", test_sim_true$stan_data$I, "\n")

    for (r in seq_len(R)) {

      cat("\n============================\n")
      cat("Scenario", scenario_id, "| Replicate", r, "of", R, "\n")
      cat("============================\n")

      # Training dataset generated once under D_true = 3
      train_sim_true <- simulate_trait_dataset(
        I = I_train,
        J = J,
        K = K,
        Time = Time,
        D = D_true,
        f0 = f0,
        F_star = F_star_true,
        ksi = ksi_true,
        B_array = B_array_true,
        sigma_lambda = sigma_lambda,
        sigma_y = sigma_y,
        alpha0 = alpha0,
        alpha_lr = alpha_lr_true,
        c_offset = c_offset,
        seed = 123 + 100 * scenario_id + r
      )

      cat("Training ASD count:", sum(train_sim_true$stan_data$ASD),
          "of", train_sim_true$stan_data$I, "\n")

      if (length(unique(train_sim_true$stan_data$ASD)) < 2) {
        cat("Skipping replicate", r, ": training data has one class only.\n")
        next
      }

      # Fit same training/test data using different D_fit
      for (D_fit in D_fit_grid) {

        cat("\n----------------------------------------\n")
        cat("Fitting D_fit =", D_fit,
            "to data generated under D_true =", D_true, "\n")
        cat("----------------------------------------\n")

        stan_data_train_fit <- make_stan_data_for_fit(
          sim_obj = train_sim_true,
          D_fit = D_fit
        )

        stan_data_test_fit <- make_stan_data_for_fit(
          sim_obj = test_sim_true,
          D_fit = D_fit
        )

        fit_sim <- tryCatch(
          rstan::vb(
            stan_mod,
            data = stan_data_train_fit,
            algorithm = "meanfield",
            iter = 15000,
            grad_samples = 2,
            eval_elbo = 100,
            output_samples = output_samples,
            seed = 1000 + 100 * scenario_id + 10 * r + D_fit
          ),
          error = function(e) {
            message("VB failed for D_fit = ", D_fit, ": ", e$message)
            return(NULL)
          }
        )

        if (is.null(fit_sim)) {
          next
        }

        save(
          fit_sim,
          train_sim_true,
          test_sim_true,
          stan_data_train_fit,
          stan_data_test_fit,
          file = file.path(
            save_dir,
            paste0(
              "fit_Dtrue_", D_true,
              "_Dfit_", D_fit,
              "_scenario_", scenario_id,
              "_alpha_", alpha_val,
              "_rep_", r,
              ".RData"
            )
          )
        )

        post <- rstan::extract(fit_sim)

        prob_vec <- numeric(stan_data_test_fit$I)

        for (i in seq_len(stan_data_test_fit$I)) {

          pred_i <- predict_subject_by_draws(
            subject_id = i,
            full_dat = stan_data_test_fit,
            post = post,
            max_draws = max_draws
          )

          prob_vec[i] <- pred_i$prob_mean
        }

        prob_df <- data.frame(
          method = "Proposed Bayesian Trait Model",
          scenario = scenario_id,
          rep = r,
          D_true = D_true,
          D_fit = D_fit,
          c_B = c_B_val,
          alpha_strength = alpha_val,
          subject_id = seq_len(stan_data_test_fit$I),
          y_true = stan_data_test_fit$ASD,
          prob_ASD = prob_vec
        )

        prob_all[[paste0(
          "Dtrue_", D_true,
          "_Dfit_", D_fit,
          "_scenario_", scenario_id,
          "_rep_", r
        )]] <- prob_df

        metrics_r <- compute_binary_metrics(
          y_true = prob_df$y_true,
          prob = prob_df$prob_ASD,
          threshold = 0.5
        )

        results_all <- rbind(
          results_all,
          data.frame(
            method = "Proposed Bayesian Trait Model",
            scenario = scenario_id,
            rep = r,
            D_true = D_true,
            D_fit = D_fit,
            c_B = c_B_val,
            alpha_strength = alpha_val,
            metrics_r
          )
        )

        save(
          results_all,
          prob_all,
          file = file.path(
            save_dir,
            "misspecification_running_results.RData"
          )
        )
      }
    }

    scenario_id <- scenario_id + 1
  }
}

#============================================================
# 13. Final summaries
#============================================================

prob_all_df <- do.call(rbind, prob_all)

summary_D_misspec <- aggregate(
  cbind(
    AUC,
    Accuracy,
    Sensitivity,
    Specificity,
    Balanced_Accuracy
  ) ~ D_true + D_fit + scenario + c_B + alpha_strength,
  data = results_all,
  FUN = function(x) c(
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE)
  )
)

summary_D_misspec <- do.call(data.frame, summary_D_misspec)

colnames(summary_D_misspec) <- c(
  "D_true",
  "D_fit",
  "scenario",
  "c_B",
  "alpha_strength",
  "AUC_mean", "AUC_sd",
  "Accuracy_mean", "Accuracy_sd",
  "Sensitivity_mean", "Sensitivity_sd",
  "Specificity_mean", "Specificity_sd",
  "Balanced_Accuracy_mean", "Balanced_Accuracy_sd"
)

format_mean_sd <- function(mean, sd, digits = 3) {
  sprintf(
    paste0("%.", digits, "f (%.", digits, "f)"),
    mean,
    sd
  )
}

publication_table <- data.frame(
  D_true = summary_D_misspec$D_true,
  D_fit = summary_D_misspec$D_fit,
  Scenario = summary_D_misspec$scenario,
  c_B = summary_D_misspec$c_B,
  Alpha = summary_D_misspec$alpha_strength,
  AUC = format_mean_sd(
    summary_D_misspec$AUC_mean,
    summary_D_misspec$AUC_sd
  ),
  Accuracy = format_mean_sd(
    summary_D_misspec$Accuracy_mean,
    summary_D_misspec$Accuracy_sd
  ),
  Sensitivity = format_mean_sd(
    summary_D_misspec$Sensitivity_mean,
    summary_D_misspec$Sensitivity_sd
  ),
  Specificity = format_mean_sd(
    summary_D_misspec$Specificity_mean,
    summary_D_misspec$Specificity_sd
  ),
  Balanced_Accuracy = format_mean_sd(
    summary_D_misspec$Balanced_Accuracy_mean,
    summary_D_misspec$Balanced_Accuracy_sd
  )
)

print(results_all)
print(summary_D_misspec)
print(publication_table)

#save(
  #results_all,
  #prob_all_df,
  #summary_D_misspec,
  #publication_table,
  #file = file.path(save_dir, "misspecification_final_results.RData")
#)

#write.csv(
 # results_all,
 # file = file.path(save_dir, "misspecification_all_replicate_results.csv"),
 # row.names = FALSE
#)

#write.csv(
 # summary_D_misspec,
 # file = file.path(save_dir, "misspecification_summary_results.csv"),
 # row.names = FALSE
#)

write.csv(
  publication_table,
  file = file.path(save_dir, "misspecification_publication_table.csv"),
  row.names = FALSE
)


