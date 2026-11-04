

#============================================================
# FULL SIMULATION SCRIPT
# Proposed Bayesian trait model vs FPCA + Logistic classifier
# Global FPCA with 80% variance explained rule
# Works for D = 1, 3, 5, 8,10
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
# 2. Helper functions for f0 and F_star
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
    time_grid = time_grid,
    beta0 = beta0,
    lower_tilde = bounds["lower"],
    upper_tilde = bounds["upper"],
    lower_used = lower_use,
    upper_used = upper_use
  )
}

simulate_Fstar_bspline <- function(Time = 232,
                                   D = 1,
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
  gamma_mat <- matrix(NA_real_, nrow = ncol(BF), ncol = D)

  for (d in seq_len(D)) {
    gamma_d <- runif(ncol(BF), min = -coef_bound, max = coef_bound)
    gamma_mat[, d] <- gamma_d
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
    F_star_raw = F_star_raw,
    gamma_mat = gamma_mat,
    time_grid = time_grid
  )
}

#============================================================
# 3. Simulate one trait-only dataset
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
    Y_tilde_raw = Y_tilde,
    Y_tilde_for_stan = Y_tilde_for_stan,
    Y_original = Y_original
  )

  list(
    stan_data = stan_data,
    truth = truth
  )
}

#============================================================
# 4. Safe posterior extraction for one VB draw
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
# 5. Proposed Bayesian prediction functions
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
# 6. Metrics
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
# 7. FPCA + Logistic comparator
#============================================================

make_subject_curve_matrix <- function(stan_data) {

  I    <- stan_data$I
  J    <- stan_data$J
  K    <- stan_data$K
  Time <- stan_data$Time

  P <- J * K * Time
  X <- matrix(NA_real_, nrow = I, ncol = P)

  for (i in seq_len(I)) {

    vec_i <- c()

    for (j in seq_len(J)) {
      for (k in seq_len(K)) {

        idx <- which(
          stan_data$ID == i &
            stan_data$E == j &
            stan_data$AU == k
        )

        if (length(idx) != 1) {
          stop("Each subject-emotion-AU combination must have exactly one curve.")
        }

        vec_i <- c(vec_i, stan_data$Y_Curves[, idx])
      }
    }

    X[i, ] <- vec_i
  }

  colnames(X) <- paste0("V", seq_len(ncol(X)))
  X
}

fit_fpca_features <- function(X_train,
                              X_test,
                              var_explained_cutoff = 0.80,
                              max_npc = max_npc,
                              center = TRUE,
                              scale. = FALSE) {

  pca_fit <- prcomp(
    X_train,
    center = center,
    scale. = scale.
  )

  var_explained <- pca_fit$sdev^2 / sum(pca_fit$sdev^2)
  cum_var_explained <- cumsum(var_explained)

  npc_use <- which(cum_var_explained >= var_explained_cutoff)[1]

  npc_use <- min(
    npc_use,
    max_npc,
    nrow(X_train) - 1,
    ncol(X_train)
  )

  train_scores <- pca_fit$x[, seq_len(npc_use), drop = FALSE]

  test_scores <- predict(
    pca_fit,
    newdata = X_test
  )[, seq_len(npc_use), drop = FALSE]

  colnames(train_scores) <- paste0("FPC", seq_len(npc_use))
  colnames(test_scores)  <- paste0("FPC", seq_len(npc_use))

  list(
    pca_fit = pca_fit,
    train_scores = train_scores,
    test_scores = test_scores,
    npc_use = npc_use,
    var_explained = var_explained,
    cum_var_explained = cum_var_explained,
    variance_explained_by_selected = cum_var_explained[npc_use],
    variance_cutoff = var_explained_cutoff
  )
}

fit_fpca_logistic <- function(train_scores, y_train) {

  dat_train <- data.frame(
    ASD = as.integer(y_train),
    train_scores
  )

  glm(
    ASD ~ .,
    data = dat_train,
    family = binomial(),
    control = glm.control(maxit = 1000)
  )
}

predict_fpca_logistic <- function(glm_fit, test_scores) {

  as.numeric(
    predict(
      glm_fit,
      newdata = data.frame(test_scores),
      type = "response"
    )
  )
}

run_fpca_logistic <- function(stan_data_train,
                              stan_data_test,
                              var_explained_cutoff = 0.80,
                              max_npc = max_npc,
                              threshold = 0.5) {

  X_train <- make_subject_curve_matrix(stan_data_train)
  X_test  <- make_subject_curve_matrix(stan_data_test)

  y_train <- stan_data_train$ASD
  y_test  <- stan_data_test$ASD

  if (length(unique(y_train)) < 2) {
    return(list(
      prob_df = NULL,
      metrics = NULL,
      pca_fit = NULL,
      glm_fit = NULL
    ))
  }

  fpca_obj <- fit_fpca_features(
    X_train = X_train,
    X_test = X_test,
    var_explained_cutoff = var_explained_cutoff,
    max_npc = max_npc,
    center = TRUE,
    scale. = FALSE
  )

  glm_fit <- tryCatch(
    fit_fpca_logistic(
      train_scores = fpca_obj$train_scores,
      y_train = y_train
    ),
    error = function(e) {
      message("FPCA logistic failed: ", e$message)
      return(NULL)
    }
  )

  if (is.null(glm_fit)) {
    return(list(
      prob_df = NULL,
      metrics = NULL,
      pca_fit = fpca_obj$pca_fit,
      glm_fit = NULL
    ))
  }

  prob_test <- predict_fpca_logistic(
    glm_fit = glm_fit,
    test_scores = fpca_obj$test_scores
  )

  prob_df <- data.frame(
    subject_id = seq_len(stan_data_test$I),
    y_true = y_test,
    prob_ASD = prob_test
  )

  metrics <- compute_binary_metrics(
    y_true = prob_df$y_true,
    prob = prob_df$prob_ASD,
    threshold = threshold
  )

  metrics$Num_FPCs <- fpca_obj$npc_use
  metrics$Variance_Explained <- fpca_obj$variance_explained_by_selected

  list(
    prob_df = prob_df,
    metrics = metrics,
    pca_fit = fpca_obj$pca_fit,
    glm_fit = glm_fit,
    train_scores = fpca_obj$train_scores,
    test_scores = fpca_obj$test_scores,
    npc_use = fpca_obj$npc_use,
    variance_explained_by_selected = fpca_obj$variance_explained_by_selected,
    var_explained = fpca_obj$var_explained,
    cum_var_explained = fpca_obj$cum_var_explained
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

D <- 1   # Change to 1, 3, 5

sigma_xi <- 0.5
sigma_lambda <- 0.3
sigma_y <- 0.2

c_offset <- 0.01
alpha0 <- qlogis(21 / 55)

c_B_grid <- c(0.5)
alpha_grid <- c(0.5,1,2)

var_explained_cutoff <- 0.80
max_npc <- 200

output_samples <- 300
max_draws <- 300

# Save all simulation outputs to this single requested folder.
save_dir <- file.path("results", "Simulation_Study", "D1_K3")
dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)

#============================================================
# 9. Generate f0 and F_star
#============================================================

f0_obj <- simulate_f0_bspline(
  Time = Time,
  df0 = 6,
  c_offset = c_offset,
  upper_fraction = 0.75,
  seed = 101
)

F_obj <- simulate_Fstar_bspline(
  Time = Time,
  D = D,
  dfF = 6,
  coef_bound = 1,
  normalize = TRUE,
  seed = 102
)

f0 <- f0_obj$f0
F_star <- F_obj$F_star
F <- cbind(f0, F_star)

stopifnot(length(f0) == Time)
stopifnot(all(dim(F_star) == c(Time, D)))
stopifnot(all(dim(F) == c(Time, D + 1)))

cat("Original-scale f0 range:\n")
print(range(inv_c_function(c_offset, f0)))

#============================================================
# 10. Generate ksi once
#============================================================

set.seed(123)

ksi <- array(NA_real_, dim = c(J, D, K))

for (j in seq_len(J)) {
  for (k in seq_len(K)) {
    ksi[j, , k] <- rnorm(D, mean = 0, sd = sigma_xi)
  }
}

#============================================================
# 11. Compile Stan once
#============================================================

stan_file <- file.path("stan", "STAN_file.stan")
if (!file.exists(stan_file)) stop("Stan model not found: ", stan_file)
stan_mod <- rstan::stan_model(file = stan_file)

#============================================================
# 12. Storage
#============================================================

results_all <- data.frame(
  method = character(),
  scenario = integer(),
  rep = integer(),
  c_B = numeric(),
  alpha_strength = numeric(),
  AUC = numeric(),
  Threshold = numeric(),
  Accuracy = numeric(),
  Sensitivity = numeric(),
  Specificity = numeric(),
  Balanced_Accuracy = numeric(),
  Num_FPCs = numeric(),
  Variance_Explained = numeric()
)

prob_all <- list()
scenario_id <- 1

#============================================================
# 13. Scenario loop
#============================================================

for (c_B_val in c_B_grid) {
  for (alpha_val in alpha_grid) {

    cat("\n##################################################\n")
    cat("Scenario", scenario_id, "\n")
    cat("c_B =", c_B_val, "| alpha_strength =", alpha_val, "\n")
    cat("##################################################\n")

    alpha_lr <- rep(0, D)
    alpha_lr[1] <- alpha_val

    set.seed(5000 + scenario_id)

    B_array <- array(NA_real_, dim = c(J, K, D, D))

    for (j in seq_len(J)) {
      for (k in seq_len(K)) {
        B_array[j, k, , ] <- matrix(
          sample(c(-1, 0, 1), D * D, replace = TRUE),
          nrow = D,
          ncol = D
        ) * c_B_val
      }
    }

    test_sim <- simulate_trait_dataset(
      I = I_test,
      J = J,
      K = K,
      Time = Time,
      D = D,
      f0 = f0,
      F_star = F_star,
      ksi = ksi,
      B_array = B_array,
      sigma_lambda = sigma_lambda,
      sigma_y = sigma_y,
      alpha0 = alpha0,
      alpha_lr = alpha_lr,
      c_offset = c_offset,
      seed = 999 + scenario_id
    )

    stan_data_test <- test_sim$stan_data

    cat("Test ASD count:", sum(stan_data_test$ASD), "of", stan_data_test$I, "\n")
    cat("Test original AU range:\n")
    print(range(test_sim$truth$Y_original))

    for (r in seq_len(R)) {

      cat("\n============================\n")
      cat("Scenario", scenario_id, "| Replicate", r, "of", R, "\n")
      cat("============================\n")

      train_sim <- simulate_trait_dataset(
        I = I_train,
        J = J,
        K = K,
        Time = Time,
        D = D,
        f0 = f0,
        F_star = F_star,
        ksi = ksi,
        B_array = B_array,
        sigma_lambda = sigma_lambda,
        sigma_y = sigma_y,
        alpha0 = alpha0,
        alpha_lr = alpha_lr,
        c_offset = c_offset,
        seed = 123 + 100 * scenario_id + r
      )

      stan_data_train <- train_sim$stan_data

      cat("Training ASD count:", sum(stan_data_train$ASD), "of", stan_data_train$I, "\n")

      if (length(unique(stan_data_train$ASD)) < 2) {
        cat("Skipping replicate", r, ": training data has one class only.\n")
        next
      }

      #============================================================
      # FPCA + Logistic
      #============================================================

      cat("Running FPCA + Logistic with 80% variance rule...\n")

      fpca_logit_res <- run_fpca_logistic(
        stan_data_train = stan_data_train,
        stan_data_test = stan_data_test,
        var_explained_cutoff = var_explained_cutoff,
        max_npc = max_npc,
        threshold = 0.5
      )

      if (!is.null(fpca_logit_res$metrics)) {

        results_all <- rbind(
          results_all,
          data.frame(
            method = "FPCA + Logistic",
            scenario = scenario_id,
            rep = r,
            c_B = c_B_val,
            alpha_strength = alpha_val,
            fpca_logit_res$metrics
          )
        )

        prob_all[[paste0("FPCA_Logistic_scenario_", scenario_id, "_rep_", r)]] <-
          data.frame(
            method = "FPCA + Logistic",
            scenario = scenario_id,
            rep = r,
            c_B = c_B_val,
            alpha_strength = alpha_val,
            fpca_logit_res$prob_df,
            Num_FPCs = fpca_logit_res$npc_use,
            Variance_Explained = fpca_logit_res$variance_explained_by_selected
          )
      }

      #============================================================
      # Proposed Bayesian Trait Model
      #============================================================

      cat("Running proposed Bayesian trait model...\n")

      fit_sim <- tryCatch(
        rstan::vb(
          stan_mod,
          data = stan_data_train,
          algorithm = "meanfield",
          iter = 15000,
          grad_samples = 2,
          eval_elbo = 100,
          output_samples = output_samples,
          seed = 1000 + 100 * scenario_id + r
        ),
        error = function(e) {
          message("VB failed: ", e$message)
          return(NULL)
        }
      )

      if (is.null(fit_sim)) {
        next
      }

      save(
        fit_sim,
        train_sim,
        stan_data_train,
        file = file.path(
          save_dir,
          paste0(
            "fit_scenario_", scenario_id,
            "_cB_", c_B_val,
            "_alpha_", alpha_val,
            "_rep_", r,
            ".RData"
          )
        )
      )

      post <- rstan::extract(fit_sim)

      prob_vec <- numeric(stan_data_test$I)

      for (i in seq_len(stan_data_test$I)) {

        pred_i <- predict_subject_by_draws(
          subject_id = i,
          full_dat = stan_data_test,
          post = post,
          max_draws = max_draws
        )

        prob_vec[i] <- pred_i$prob_mean
      }

      prob_df <- data.frame(
        method = "Proposed Bayesian Trait Model",
        scenario = scenario_id,
        rep = r,
        c_B = c_B_val,
        alpha_strength = alpha_val,
        subject_id = seq_len(stan_data_test$I),
        y_true = stan_data_test$ASD,
        prob_ASD = prob_vec,
        Num_FPCs = NA,
        Variance_Explained = NA
      )

      prob_all[[paste0("Proposed_scenario_", scenario_id, "_rep_", r)]] <- prob_df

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
          c_B = c_B_val,
          alpha_strength = alpha_val,
          metrics_r,
          Num_FPCs = NA,
          Variance_Explained = NA
        )
      )

      save(
        results_all,
        prob_all,
        file = file.path(save_dir, "simulation_grid_running_results_with_FPCA_80var_logistic.RData")
      )
    }

    scenario_id <- scenario_id + 1
  }
}

#============================================================
# 14. Final summaries
#============================================================

prob_all_df <- do.call(rbind, prob_all)

summary_perf <- aggregate(
  cbind(
    AUC,
    Accuracy,
    Sensitivity,
    Specificity,
    Balanced_Accuracy
  ) ~ method + scenario + c_B + alpha_strength,
  data = results_all,
  FUN = function(x) c(
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE)
  )
)

summary_perf <- do.call(data.frame, summary_perf)

colnames(summary_perf) <- c(
  "method",
  "scenario",
  "c_B",
  "alpha_strength",
  "AUC_mean", "AUC_sd",
  "Accuracy_mean", "Accuracy_sd",
  "Sensitivity_mean", "Sensitivity_sd",
  "Specificity_mean", "Specificity_sd",
  "Balanced_Accuracy_mean", "Balanced_Accuracy_sd"
)

fpca_only <- results_all[results_all$method == "FPCA + Logistic", ]

summary_fpca <- aggregate(
  cbind(
    Num_FPCs,
    Variance_Explained
  ) ~ method + scenario + c_B + alpha_strength,
  data = fpca_only,
  FUN = function(x) c(
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE)
  )
)

summary_fpca <- do.call(data.frame, summary_fpca)

colnames(summary_fpca) <- c(
  "method",
  "scenario",
  "c_B",
  "alpha_strength",
  "Num_FPCs_mean", "Num_FPCs_sd",
  "Variance_Explained_mean", "Variance_Explained_sd"
)

summary_grid <- merge(
  summary_perf,
  summary_fpca,
  by = c("method", "scenario", "c_B", "alpha_strength"),
  all.x = TRUE
)

format_mean_sd <- function(mean, sd, digits = 3) {
  ifelse(
    is.na(mean),
    "",
    sprintf(
      paste0("%.", digits, "f (%.", digits, "f)"),
      mean,
      sd
    )
  )
}

publication_table <- data.frame(
  Method = summary_grid$method,
  Scenario = summary_grid$scenario,
  c_B = summary_grid$c_B,
  Alpha = summary_grid$alpha_strength,
  AUC = format_mean_sd(summary_grid$AUC_mean, summary_grid$AUC_sd),
  Accuracy = format_mean_sd(summary_grid$Accuracy_mean, summary_grid$Accuracy_sd),
  Sensitivity = format_mean_sd(summary_grid$Sensitivity_mean, summary_grid$Sensitivity_sd),
  Specificity = format_mean_sd(summary_grid$Specificity_mean, summary_grid$Specificity_sd),
  Balanced_Accuracy = format_mean_sd(
    summary_grid$Balanced_Accuracy_mean,
    summary_grid$Balanced_Accuracy_sd
  ),
  Num_FPCs = format_mean_sd(
    summary_grid$Num_FPCs_mean,
    summary_grid$Num_FPCs_sd
  ),
  Variance_Explained = format_mean_sd(
    summary_grid$Variance_Explained_mean,
    summary_grid$Variance_Explained_sd
  )
)

print(results_all)
print(summary_grid)
print(publication_table)

save(
  results_all,
  prob_all_df,
  summary_grid,
  publication_table,
  file = file.path(save_dir, "simulation_grid_final_results_with_FPCA_80var_logistic.RData")
)

write.csv(
  results_all,
  file = file.path(save_dir, "all_replicate_results_with_FPCA_80var_logistic.csv"),
  row.names = FALSE
)

write.csv(
  summary_grid,
  file = file.path(save_dir, "summary_results_with_FPCA_80var_logistic.csv"),
  row.names = FALSE
)

write.csv(
  publication_table,
  file = file.path(save_dir, "publication_table_with_FPCA_80var_logistic.csv"),
  row.names = FALSE
)
