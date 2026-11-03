# 07 Elbo Dimension Selection
# Extracted from the submitted Code.Rmd with analysis logic preserved.
# Machine-specific quoted paths were replaced with relative locations.
# IMPORTANT: requires the original Stan model, private input files, and manual
# review of concatenated Windows paths / run order; see docs/REPRODUCIBILITY_AUDIT.md.
# Run from repository root. Outputs are written to results/.

library(rstan)
library(pROC)
library(ggplot2)

        AU_names <- c("AU01","AU02","AU04","AU05","AU06","AU07","AU09",
              "AU10","AU12","AU14","AU15","AU17","AU20","AU23",
              "AU25","AU26","AU45")

# All data
file_path_data_AU_all <- file.path("data", "private", "Data_all.RData")
load(file_path_data_AU_all)

load(file.path("data", "private", "full_parsed.RData"))

load(file.path("data", "private", "folds.RData"))

# RStan settings
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())
stan_mod <- rstan::stan_model("STAN_Paper2_theta_Identity.stan")



#This code assumes you already created: stan_data_base and folds:
# and that your Stan parameter declarations are:
# matrix[D, K] ksi[J];
# matrix[D, D] array_of_matrices[J, K];
# matrix[Time, D + 1] F;
#------------------------------------------------------------
# Base Stan data: quantities that do not depend on D
#------------------------------------------------------------
stan_data_base <- list(
  I = full_parsed$I,
  N = full_parsed$N,
  K = length(AU_names),
  J = 4,
  Time = 232,

  AU = as.integer(full_parsed$AU),
  E  = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),

  Y_Curves = full_parsed$Y_Curves,
  ASD = as.integer(full_parsed$ASD),

  I_T = diag(232),

  alpha = 0.1,
  beta = 0.1
)

#2. Create Stan data for a selected D
make_stan_data_D <- function(stan_data_base, D_new) {

  D_new <- as.integer(D_new)

  if (length(D_new) != 1L || is.na(D_new) || D_new < 1L) {
    stop("D_new must be one positive integer.")
  }

  dat_D <- stan_data_base

  dat_D$D <- D_new
  dat_D$I_D <- diag(D_new)
  dat_D$O_D <- rep(0, D_new)
  dat_D$I_D_4 <- 4 * diag(D_new)
  dat_D$shrI_D <- diag(1e-4, D_new)

  dat_D
}

#3. Subset Stan data by subject

#This function keeps only the selected training subjects and reindexes them from 1,…,I-train.

subset_stan_data_subjects <- function(dat, keep_subjects) {

  keep_subjects <- sort(unique(as.integer(keep_subjects)))

  if (length(keep_subjects) == 0L) {
    stop("No training subjects were supplied.")
  }

  if (
    any(keep_subjects < 1L) ||
    any(keep_subjects > dat$I)
  ) {
    stop("Subject indices are outside the range 1,...,I.")
  }

  keep_obs <- dat$ID %in% keep_subjects

  if (!any(keep_obs)) {
    stop("No curves were found for the selected subjects.")
  }

  new_ID <- match(
    dat$ID[keep_obs],
    keep_subjects
  )

  train_dat <- list(
    I = length(keep_subjects),
    N = sum(keep_obs),
    K = dat$K,
    J = dat$J,
    Time = dat$Time,
    D = dat$D,

    AU = as.integer(dat$AU[keep_obs]),
    E = as.integer(dat$E[keep_obs]),
    ID = as.integer(new_ID),

    Y_Curves = dat$Y_Curves[, keep_obs, drop = FALSE],
    ASD = as.integer(dat$ASD[keep_subjects]),

    I_T = dat$I_T,
    I_D = dat$I_D,
    O_D = dat$O_D,
    I_D_4 = dat$I_D_4,
    shrI_D = dat$shrI_D,

    alpha = dat$alpha,
    beta = dat$beta
  )

  stopifnot(
    train_dat$I == length(train_dat$ASD),
    train_dat$N == ncol(train_dat$Y_Curves),
    train_dat$N == length(train_dat$AU),
    train_dat$N == length(train_dat$E),
    train_dat$N == length(train_dat$ID),
    all(train_dat$ID %in% seq_len(train_dat$I))
  )

  train_dat
}

#-------------------------------------------------------------------------

#4. Fix the first CV split
# This is the key part showing that only one fixed split is used.
# Fold 1 is always held out
#-------------------------------------------------------------------------
test_subjects <- sort(as.integer(folds[[1]]))

# The remaining subjects are always used for training
train_subjects <- setdiff(
  seq_len(stan_data_base$I),
  test_subjects
)

cat("Fixed training subjects:\n")
print(train_subjects)

cat("\nFixed held-out subjects:\n")
print(test_subjects)

cat("\nTraining sample size:", length(train_subjects), "\n")
cat("Held-out sample size:", length(test_subjects), "\n")

cat("\nTraining class counts:\n")
print(table(stan_data_base$ASD[train_subjects]))

cat("\nHeld-out class counts:\n")
print(table(stan_data_base$ASD[test_subjects]))

stopifnot(
  length(intersect(train_subjects, test_subjects)) == 0L,
  identical(
    sort(c(train_subjects, test_subjects)),
    seq_len(stan_data_base$I)
  )
)

#-----------------------------------------------------------------------

#5. Fit VB and capture the ELBO output

#-----------------------------------------------------------------------


run_vb_capture_output <- function(stan_mod,
                                  stan_data,
                                  console_file,
                                  sample_file,
                                  iter = 45000,
                                  grad_samples = 4,
                                  elbo_samples = 100,
                                  eval_elbo = 100,
                                  output_samples = 1000,
                                  seed = 123) {

  dir.create(
    dirname(console_file),
    recursive = TRUE,
    showWarnings = FALSE
  )

  con <- file(console_file, open = "wt")

  old_output_sink <- sink.number(type = "output")
  old_message_sink <- sink.number(type = "message")

  fit <- NULL

  tryCatch(
    {
      sink(con, type = "output", split = TRUE)
      sink(con, type = "message")

      fit <- rstan::vb(
        object = stan_mod,
        data = stan_data,
        algorithm = "meanfield",
        iter = iter,
        grad_samples = grad_samples,
        elbo_samples = elbo_samples,
        eval_elbo = eval_elbo,
        output_samples = output_samples,
        sample_file = sample_file,
        seed = seed
      )
    },
    finally = {

      while (sink.number(type = "message") > old_message_sink) {
        sink(type = "message")
      }

      while (sink.number(type = "output") > old_output_sink) {
        sink(type = "output")
      }

      close(con)
    }
  )

  if (is.null(fit)) {
    stop("VB fitting failed.")
  }

  fit
}

#6. Extract the ELBO trajectory

extract_elbo_trajectory <- function(console_file) {

  if (!file.exists(console_file)) {
    warning("Console file was not found: ", console_file)

    return(
      data.frame(
        iteration = integer(),
        ELBO = numeric()
      )
    )
  }

  output <- readLines(
    console_file,
    warn = FALSE
  )

  output <- gsub(
    "^.*Chain [0-9]+:\\s*",
    "",
    output
  )

  output <- trimws(output)

  candidate_lines <- grep(
    pattern = paste0(
      "^[0-9]+\\s+",
      "[-+]?[0-9]*\\.?[0-9]+",
      "([eE][-+]?[0-9]+)?\\s+",
      "[-+]?[0-9]*\\.?[0-9]+",
      "([eE][-+]?[0-9]+)?"
    ),
    x = output,
    value = TRUE
  )

  if (length(candidate_lines) == 0L) {

    warning(
      "No ELBO rows were detected in ",
      console_file
    )

    return(
      data.frame(
        iteration = integer(),
        ELBO = numeric()
      )
    )
  }

  parsed <- lapply(
    candidate_lines,
    function(line) {

      values <- suppressWarnings(
        as.numeric(
          strsplit(trimws(line), "\\s+")[[1]]
        )
      )

      values <- values[is.finite(values)]

      if (length(values) < 2L) {
        return(NULL)
      }

      data.frame(
        iteration = as.integer(values[1]),
        ELBO = as.numeric(values[2])
      )
    }
  )

  parsed <- Filter(
    Negate(is.null),
    parsed
  )

  if (length(parsed) == 0L) {
    return(
      data.frame(
        iteration = integer(),
        ELBO = numeric()
      )
    )
  }

  elbo <- do.call(rbind, parsed)

  elbo <- elbo[
    is.finite(elbo$iteration) &
      is.finite(elbo$ELBO),
    ,
    drop = FALSE
  ]

  elbo <- elbo[
    order(elbo$iteration),
    ,
    drop = FALSE
  ]

  elbo <- elbo[
    !duplicated(elbo$iteration, fromLast = TRUE),
    ,
    drop = FALSE
  ]

  rownames(elbo) <- NULL

  elbo
}

#------------------------------------------------------------------------
#7. Extract one posterior draw safely (if we have D=1)
#------------------------------------------------------------------------
extract_parameter_draw <- function(post,
                                   draw,
                                   J,
                                   K,
                                   D,
                                   Time) {

  ksi_s <- array(
    post$ksi[
      draw,
      ,
      ,
      ,
      drop = FALSE
    ],
    dim = c(J, D, K)
  )

  B_s <- array(
    post$array_of_matrices[
      draw,
      ,
      ,
      ,
      ,
      drop = FALSE
    ],
    dim = c(J, K, D, D)
  )

  F_s <- matrix(
    post$F[
      draw,
      ,
      ,
      drop = FALSE
    ],
    nrow = Time,
    ncol = D + 1L
  )

  list(
    ksi = ksi_s,
    B = B_s,
    F = F_s,
    sigma_lambda = as.numeric(post$sigma_lambda[draw]),
    sigma_y = as.numeric(post$sigma_y[draw])
  )
}

#----------------------------------------------------------------------
#8. Estimate θ-i with the Woodbury identity
#----------------------------------------------------------------------

estimate_theta_trait_woodbury_draw <- function(subject_id,
                                                full_dat,
                                                pars_s) {

  D <- full_dat$D

  obs_i <- which(
    full_dat$ID == subject_id
  )

  if (length(obs_i) == 0L) {
    return(rep(NA_real_, D))
  }

  F <- pars_s$F
  f0 <- F[, 1]

  F_star <- F[
    ,
    2:(D + 1L),
    drop = FALSE
  ]

  sigma_lambda2 <- pars_s$sigma_lambda^2
  sigma_y2 <- pars_s$sigma_y^2

  if (
    !is.finite(sigma_lambda2) ||
    !is.finite(sigma_y2) ||
    sigma_lambda2 <= 0 ||
    sigma_y2 <= 0
  ) {
    return(rep(NA_real_, D))
  }

  M <- (1 / sigma_lambda2) * diag(D) +
    (1 / sigma_y2) * crossprod(F_star)

  M <- M + diag(1e-10, D)

  M_chol <- tryCatch(
    chol(M),
    error = function(e) NULL
  )

  if (is.null(M_chol)) {
    return(rep(NA_real_, D))
  }

  apply_Cinv <- function(V) {

    vector_input <- is.null(dim(V))

    V_mat <- if (vector_input) {
      matrix(V, ncol = 1L)
    } else {
      as.matrix(V)
    }

    FtV <- crossprod(
      F_star,
      V_mat
    )

    temp <- backsolve(
      M_chol,
      forwardsolve(
        t(M_chol),
        FtV
      )
    )

    result <- V_mat / sigma_y2 -
      F_star %*% temp / sigma_y2^2

    if (vector_input) {
      as.numeric(result)
    } else {
      result
    }
  }

  posterior_precision <- diag(D)
  posterior_rhs <- rep(0, D)

  for (n in obs_i) {

    j <- full_dat$E[n]
    k <- full_dat$AU[n]

    y_n <- full_dat$Y_Curves[, n]

    xi_jk <- as.numeric(
      pars_s$ksi[j, , k]
    )

    B_jk <- matrix(
      pars_s$B[j, k, , ],
      nrow = D,
      ncol = D
    )

    baseline_jk <- as.numeric(
      f0 + F_star %*% xi_jk
    )

    functional_design_jk <- F_star %*% B_jk

    residual_n <- y_n - baseline_jk

    Cinv_design <- apply_Cinv(
      functional_design_jk
    )

    Cinv_residual <- apply_Cinv(
      residual_n
    )

    posterior_precision <-
      posterior_precision +
      crossprod(
        functional_design_jk,
        Cinv_design
      )

    posterior_rhs <-
      posterior_rhs +
      as.numeric(
        crossprod(
          functional_design_jk,
          Cinv_residual
        )
      )
  }

  posterior_precision <-
    posterior_precision +
    diag(1e-10, D)

  theta_hat <- tryCatch(
    solve(
      posterior_precision,
      posterior_rhs
    ),
    error = function(e) rep(NA_real_, D)
  )

  as.numeric(theta_hat)
}

#------------------------------------------------------------------------
#     9. Predict one held-out subject using posterior draws
#------------------------------------------------------------------------

predict_subject_by_draws <- function(subject_id,
                                     full_dat,
                                     post,
                                     max_draws = 100L) {

  S_total <- length(post$alpha0)

  if (S_total < 1L) {
    stop("No posterior draws were found.")
  }

  S_use <- min(
    as.integer(max_draws),
    S_total
  )

  draw_index <- unique(
    as.integer(
      round(
        seq(
          from = 1,
          to = S_total,
          length.out = S_use
        )
      )
    )
  )

  prob_draws <- rep(
    NA_real_,
    length(draw_index)
  )

  theta_draws <- matrix(
    NA_real_,
    nrow = length(draw_index),
    ncol = full_dat$D
  )

  for (m in seq_along(draw_index)) {

    s <- draw_index[m]

    pars_s <- extract_parameter_draw(
      post = post,
      draw = s,
      J = full_dat$J,
      K = full_dat$K,
      D = full_dat$D,
      Time = full_dat$Time
    )

    theta_s <- estimate_theta_trait_woodbury_draw(
      subject_id = subject_id,
      full_dat = full_dat,
      pars_s = pars_s
    )

    theta_draws[m, ] <- theta_s

    if (any(!is.finite(theta_s))) {
      next
    }

    alpha_lr_s <- as.numeric(
      post$alpha_lr[s, ]
    )

    logit_s <- as.numeric(
      post$alpha0[s]
    ) +
      sum(alpha_lr_s * theta_s)

    prob_draws[m] <- plogis(logit_s)
  }

  valid <- is.finite(prob_draws)

  if (!any(valid)) {

    return(
      list(
        prob_mean = NA_real_,
        prob_median = NA_real_,
        prob_l95 = NA_real_,
        prob_u95 = NA_real_,
        theta_mean = rep(
          NA_real_,
          full_dat$D
        )
      )
    )
  }

  list(
    prob_mean = mean(
      prob_draws[valid]
    ),

    prob_median = median(
      prob_draws[valid]
    ),

    prob_l95 = unname(
      quantile(
        prob_draws[valid],
        0.025
      )
    ),

    prob_u95 = unname(
      quantile(
        prob_draws[valid],
        0.975
      )
    ),

    theta_mean = colMeans(
      theta_draws[
        valid,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  )
}

#----------------------------------------------------------
#10. Compute held-out AUC and classification metrics
#----------------------------------------------------------

compute_binary_metrics <- function(y_true,
                                   probability,
                                   threshold = 0.5) {

  valid <- is.finite(y_true) &
    is.finite(probability)

  y_true <- as.integer(y_true[valid])
  probability <- as.numeric(probability[valid])

  if (length(unique(y_true)) < 2L) {
    stop("The held-out subjects must contain both classes.")
  }

  roc_object <- pROC::roc(
    response = y_true,
    predictor = probability,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )

  AUC <- as.numeric(
    pROC::auc(roc_object)
  )

  predicted_class <- ifelse(
    probability >= threshold,
    1L,
    0L
  )

  confusion <- table(
    True = factor(y_true, levels = c(0, 1)),
    Predicted = factor(predicted_class, levels = c(0, 1))
  )

  TN <- as.numeric(confusion["0", "0"])
  FP <- as.numeric(confusion["0", "1"])
  FN <- as.numeric(confusion["1", "0"])
  TP <- as.numeric(confusion["1", "1"])

  Accuracy <- (TP + TN) / sum(confusion)

  Sensitivity <- if ((TP + FN) > 0) {
    TP / (TP + FN)
  } else {
    NA_real_
  }

  Specificity <- if ((TN + FP) > 0) {
    TN / (TN + FP)
  } else {
    NA_real_
  }

  Balanced_Accuracy <- mean(
    c(Sensitivity, Specificity),
    na.rm = TRUE
  )

  list(
    AUC = AUC,
    Accuracy = Accuracy,
    Sensitivity = Sensitivity,
    Specificity = Specificity,
    Balanced_Accuracy = Balanced_Accuracy,
    Threshold = threshold,
    confusion_matrix = confusion
  )
}

#------------------------------------------------------------------------
#11. Predict all fixed held-out subjects
#------------------------------------------------------------------------

predict_heldout_subjects <- function(fit_D,
                                     full_data_D,
                                     test_subjects,
                                     max_draws = 100L,
                                     threshold = 0.5) {

  post <- rstan::extract(
    fit_D,
    permuted = TRUE
  )

  predictions <- data.frame(
    subject_id = test_subjects,
    y_true = full_data_D$ASD[test_subjects],
    prob_ASD = NA_real_,
    prob_median = NA_real_,
    prob_l95 = NA_real_,
    prob_u95 = NA_real_
  )

  for (m in seq_along(test_subjects)) {

    subject_id <- test_subjects[m]

    cat(
      "Predicting subject",
      m,
      "of",
      length(test_subjects),
      "(ID =", subject_id, ")\n"
    )

    pred_i <- predict_subject_by_draws(
      subject_id = subject_id,
      full_dat = full_data_D,
      post = post,
      max_draws = max_draws
    )

    predictions$prob_ASD[m] <- pred_i$prob_mean
    predictions$prob_median[m] <- pred_i$prob_median
    predictions$prob_l95[m] <- pred_i$prob_l95
    predictions$prob_u95[m] <- pred_i$prob_u95
  }

  predictions$pred_class <- ifelse(
    predictions$prob_ASD >= threshold,
    1L,
    0L
  )

  metrics <- compute_binary_metrics(
    y_true = predictions$y_true,
    probability = predictions$prob_ASD,
    threshold = threshold
  )

  list(
    predictions = predictions,
    metrics = metrics
  )
}

#------------------------------------------------------------------------
#12. Main single-fold model-selection loop
#-------------------------------------------------------------------------

run_single_fold_D_selection <- function(stan_data_base,
                                        folds,
                                        D_grid,
                                        stan_file,
                                        save_dir,
                                        iter = 45000,
                                        grad_samples = 4,
                                        elbo_samples = 100,
                                        eval_elbo = 100,
                                        output_samples = 1000,
                                        max_prediction_draws = 100,
                                        tail_n = 5,
                                        threshold = 0.5,
                                        seed = 123) {

  dir.create(
    save_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  D_grid <- sort(unique(as.integer(D_grid)))

  if (
    length(D_grid) == 0L ||
    any(D_grid < 1L)
  ) {
    stop("D_grid must contain positive integers.")
  }

  #----------------------------------------------------------
  # Keep the first split fixed
  #----------------------------------------------------------

  test_subjects <- sort(
    as.integer(folds[[1]])
  )

  train_subjects <- setdiff(
    seq_len(stan_data_base$I),
    test_subjects
  )

  cat("\nFIXED FIRST SPLIT\n")
  cat("==============================\n")
  cat("Training subjects:", length(train_subjects), "\n")
  cat("Held-out subjects:", length(test_subjects), "\n")

  cat("\nTraining class counts:\n")
  print(table(stan_data_base$ASD[train_subjects]))

  cat("\nHeld-out class counts:\n")
  print(table(stan_data_base$ASD[test_subjects]))

  #----------------------------------------------------------
  # Compile the Stan model once
  #----------------------------------------------------------

  stan_mod <- rstan::stan_model(
    file = stan_file
  )

  results <- data.frame(
    D = integer(),
    ELBO_last = numeric(),
    ELBO_tail_mean = numeric(),
    ELBO_tail_sd = numeric(),
    ELBO_max = numeric(),
    ELBO_n = integer(),
    AUC = numeric(),
    Accuracy = numeric(),
    Sensitivity = numeric(),
    Specificity = numeric(),
    Balanced_Accuracy = numeric()
  )

  elbo_list <- list()
  prediction_list <- list()

  #==========================================================
  # Loop over D only—not over folds
  #==========================================================

  for (D_current in D_grid) {

    cat("\n========================================\n")
    cat("Fitting D =", D_current, "\n")
    cat("========================================\n")

    full_data_D <- make_stan_data_D(
      stan_data_base = stan_data_base,
      D_new = D_current
    )

    train_data_D <- subset_stan_data_subjects(
      dat = full_data_D,
      keep_subjects = train_subjects
    )

    console_file <- file.path(
      save_dir,
      paste0("VB_console_D", D_current, ".txt")
    )

    sample_file <- file.path(
      save_dir,
      paste0("VB_samples_D", D_current, ".csv")
    )

    fit_file <- file.path(
      save_dir,
      paste0("fit_D", D_current, ".RData")
    )

    #--------------------------------------------------------
    # Fit the same training subjects
    #--------------------------------------------------------

    fit_D <- run_vb_capture_output(
      stan_mod = stan_mod,
      stan_data = train_data_D,
      console_file = console_file,
      sample_file = sample_file,
      iter = iter,
      grad_samples = grad_samples,
      elbo_samples = elbo_samples,
      eval_elbo = eval_elbo,
      output_samples = output_samples,
      seed = seed + D_current
    )

    #--------------------------------------------------------
    # Extract ELBO trajectory
    #--------------------------------------------------------

    elbo_D <- extract_elbo_trajectory(
      console_file
    )

    elbo_D$D <- D_current
    elbo_list[[paste0("D", D_current)]] <- elbo_D

    if (nrow(elbo_D) > 0L) {

      n_tail <- min(
        tail_n,
        nrow(elbo_D)
      )

      tail_values <- tail(
        elbo_D$ELBO,
        n_tail
      )

      ELBO_last <- tail(
        elbo_D$ELBO,
        1
      )

      ELBO_tail_mean <- mean(
        tail_values,
        na.rm = TRUE
      )

      ELBO_tail_sd <- if (n_tail > 1L) {
        sd(tail_values, na.rm = TRUE)
      } else {
        NA_real_
      }

      ELBO_max <- max(
        elbo_D$ELBO,
        na.rm = TRUE
      )

      ELBO_n <- nrow(elbo_D)

    } else {

      ELBO_last <- NA_real_
      ELBO_tail_mean <- NA_real_
      ELBO_tail_sd <- NA_real_
      ELBO_max <- NA_real_
      ELBO_n <- 0L
    }

    #--------------------------------------------------------
    # Save fit before prediction
    #--------------------------------------------------------

    save(
      fit_D,
      train_data_D,
      full_data_D,
      train_subjects,
      test_subjects,
      elbo_D,
      file = fit_file
    )

    #--------------------------------------------------------
    # Predict the same held-out subjects
    #--------------------------------------------------------

    heldout_D <- predict_heldout_subjects(
      fit_D = fit_D,
      full_data_D = full_data_D,
      test_subjects = test_subjects,
      max_draws = max_prediction_draws,
      threshold = threshold
    )

    heldout_D$predictions$D <- D_current

    prediction_list[[paste0("D", D_current)]] <-
      heldout_D$predictions

    metrics_D <- heldout_D$metrics

    result_D <- data.frame(
      D = D_current,
      ELBO_last = ELBO_last,
      ELBO_tail_mean = ELBO_tail_mean,
      ELBO_tail_sd = ELBO_tail_sd,
      ELBO_max = ELBO_max,
      ELBO_n = ELBO_n,
      AUC = metrics_D$AUC,
      Accuracy = metrics_D$Accuracy,
      Sensitivity = metrics_D$Sensitivity,
      Specificity = metrics_D$Specificity,
      Balanced_Accuracy =
        metrics_D$Balanced_Accuracy
    )

    results <- rbind(
      results,
      result_D
    )

    print(result_D)

    save(
      results,
      elbo_list,
      prediction_list,
      train_subjects,
      test_subjects,
      file = file.path(
        save_dir,
        "D_selection_running_results.RData"
      )
    )

    rm(fit_D)
    gc()
  }

  #----------------------------------------------------------
  # Combine results
  #----------------------------------------------------------

  elbo_nonempty <- elbo_list[
    vapply(elbo_list, nrow, integer(1)) > 0L
  ]

  if (length(elbo_nonempty) > 0L) {
    elbo_all <- do.call(rbind, elbo_nonempty)
    rownames(elbo_all) <- NULL
  } else {
    elbo_all <- data.frame(
      iteration = integer(),
      ELBO = numeric(),
      D = integer()
    )
  }

  predictions_all <- do.call(
    rbind,
    prediction_list
  )

  rownames(predictions_all) <- NULL

  selected_D_ELBO <- results$D[
    which.max(results$ELBO_tail_mean)
  ]

  selected_D_AUC <- results$D[
    which.max(results$AUC)
  ]

  save(
    results,
    elbo_all,
    predictions_all,
    selected_D_ELBO,
    selected_D_AUC,
    train_subjects,
    test_subjects,
    D_grid,
    file = file.path(
      save_dir,
      "D_selection_final_results.RData"
    )
  )

  list(
    results = results,
    elbo = elbo_all,
    predictions = predictions_all,
    selected_D_ELBO = selected_D_ELBO,
    selected_D_AUC = selected_D_AUC,
    train_subjects = train_subjects,
    test_subjects = test_subjects
  )
}

#13. Run the experiment
D_grid <- c(3)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)


##########################################################################

##########################################################################


#============================================================
# Single-fold D-selection:
# ELBO + held-out AUC
# Save each Stan VB fit as an RData file
#============================================================

run_single_fold_D_selection <- function(
    stan_data_base,
    folds,
    D_grid,
    stan_file,
    save_dir,
    iter = 45000,
    grad_samples = 4,
    elbo_samples = 100,
    eval_elbo = 100,
    output_samples = 1000,
    max_prediction_draws = 100,
    tail_n = 5,
    threshold = 0.5,
    seed = 123
) {

  #----------------------------------------------------------
  # Create output directory
  #----------------------------------------------------------

  dir.create(
    save_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  #----------------------------------------------------------
  # Validate candidate D values
  #----------------------------------------------------------

  D_grid <- sort(
    unique(
      as.integer(D_grid)
    )
  )

  if (
    length(D_grid) == 0L ||
    any(is.na(D_grid)) ||
    any(D_grid < 1L)
  ) {
    stop("D_grid must contain positive integer values.")
  }

  #----------------------------------------------------------
  # Keep the first CV split fixed
  #
  # Fold 1 = held-out subjects
  # Remaining subjects = training subjects
  #----------------------------------------------------------

  test_subjects <- sort(
    as.integer(folds[[1]])
  )

  train_subjects <- setdiff(
    seq_len(stan_data_base$I),
    test_subjects
  )

  if (length(test_subjects) == 0L) {
    stop("The first fold contains no subjects.")
  }

  if (length(train_subjects) == 0L) {
    stop("No training subjects remain after holding out fold 1.")
  }

  if (length(intersect(train_subjects, test_subjects)) > 0L) {
    stop("Training and held-out subjects overlap.")
  }

  cat("\nFIXED FIRST SPLIT\n")
  cat("========================================\n")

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

  cat("\nTraining class counts:\n")
  print(
    table(
      stan_data_base$ASD[train_subjects]
    )
  )

  cat("\nHeld-out class counts:\n")
  print(
    table(
      stan_data_base$ASD[test_subjects]
    )
  )

  if (
    length(
      unique(
        stan_data_base$ASD[test_subjects]
      )
    ) < 2L
  ) {
    stop(
      "The first held-out fold must contain both NT and ASD subjects."
    )
  }

  #----------------------------------------------------------
  # Compile Stan model once
  #----------------------------------------------------------

  cat("\nCompiling Stan model...\n")

  stan_mod <- rstan::stan_model(
    file = stan_file
  )

  #----------------------------------------------------------
  # Storage
  #----------------------------------------------------------

  results <- data.frame(
    D = integer(),
    ELBO_last = numeric(),
    ELBO_tail_mean = numeric(),
    ELBO_tail_sd = numeric(),
    ELBO_max = numeric(),
    ELBO_n = integer(),
    AUC = numeric(),
    Threshold = numeric(),
    Accuracy = numeric(),
    Sensitivity = numeric(),
    Specificity = numeric(),
    Balanced_Accuracy = numeric()
  )

  elbo_list <- setNames(
    vector("list", length(D_grid)),
    paste0("D", D_grid)
  )

  prediction_list <- setNames(
    vector("list", length(D_grid)),
    paste0("D", D_grid)
  )

  fit_files <- setNames(
    character(length(D_grid)),
    paste0("D", D_grid)
  )

  #==========================================================
  # Loop over candidate values of D
  #==========================================================

  for (dd in seq_along(D_grid)) {

    D_current <- D_grid[dd]

    cat("\n========================================\n")
    cat("Fitting D =", D_current, "\n")
    cat("========================================\n")

    #--------------------------------------------------------
    # Create D-specific full dataset
    #--------------------------------------------------------

    full_data_D <- make_stan_data_D(
      stan_data_base = stan_data_base,
      D_new = D_current
    )

    #--------------------------------------------------------
    # Create training data using the same subjects for all D
    #--------------------------------------------------------

    train_data_D <- subset_stan_data_subjects(
      dat = full_data_D,
      keep_subjects = train_subjects
    )

    cat(
      "Training curves:",
      train_data_D$N,
      "\n"
    )

    #--------------------------------------------------------
    # Output file names
    #--------------------------------------------------------

    console_file <- file.path(
      save_dir,
      paste0(
        "VB_console_D",
        D_current,
        ".txt"
      )
    )

    #sample_file <- file.path(
     # save_dir,
     # paste0(
      #  "VB_samples_D",
      #  D_current,
       # ".csv"
      #)
    #)

    fit_file <- file.path(
      save_dir,
      paste0(
        "fit_first_split_D",
        D_current,
        ".RData"
      )
    )

    fit_files[dd] <- fit_file

    #--------------------------------------------------------
    # Fit model and capture ELBO output
    #--------------------------------------------------------

    fit_D <- run_vb_capture_output(
      stan_mod = stan_mod,
      stan_data = train_data_D,
      console_file = console_file,
      sample_file = sample_file,
      iter = iter,
      grad_samples = grad_samples,
      elbo_samples = elbo_samples,
      eval_elbo = eval_elbo,
      output_samples = output_samples,
      seed = seed + D_current
    )

    #--------------------------------------------------------
    # Save fit immediately
    #
    # This protects the fitted model in case a later
    # prediction step encounters an error.
    #--------------------------------------------------------

    save(
      fit_D,
      train_data_D,
      full_data_D,
      D_current,
      train_subjects,
      test_subjects,
      file = fit_file,
      compress = TRUE
    )

    cat(
      "Initial Stan fit saved to:\n",
      fit_file,
      "\n"
    )

    #--------------------------------------------------------
    # Extract ELBO trajectory
    #--------------------------------------------------------

    elbo_D <- extract_elbo_trajectory(
      console_file
    )

    if (nrow(elbo_D) > 0L) {
      elbo_D$D <- D_current
    } else {
      elbo_D <- data.frame(
        iteration = integer(),
        ELBO = numeric(),
        D = integer()
      )
    }

    elbo_list[[dd]] <- elbo_D

    #--------------------------------------------------------
    # Summarize terminal ELBO values
    #--------------------------------------------------------

    if (nrow(elbo_D) > 0L) {

      n_tail <- min(
        as.integer(tail_n),
        nrow(elbo_D)
      )

      tail_values <- tail(
        elbo_D$ELBO,
        n_tail
      )

      ELBO_last <- as.numeric(
        tail(
          elbo_D$ELBO,
          1L
        )
      )

      ELBO_tail_mean <- mean(
        tail_values,
        na.rm = TRUE
      )

      ELBO_tail_sd <- if (n_tail > 1L) {
        sd(
          tail_values,
          na.rm = TRUE
        )
      } else {
        NA_real_
      }

      ELBO_max <- max(
        elbo_D$ELBO,
        na.rm = TRUE
      )

      ELBO_n <- nrow(elbo_D)

    } else {

      ELBO_last <- NA_real_
      ELBO_tail_mean <- NA_real_
      ELBO_tail_sd <- NA_real_
      ELBO_max <- NA_real_
      ELBO_n <- 0L
    }

    #--------------------------------------------------------
    # Predict the same held-out subjects
    #--------------------------------------------------------

    heldout_D <- predict_heldout_subjects(
      fit_D = fit_D,
      full_data_D = full_data_D,
      test_subjects = test_subjects,
      max_draws = max_prediction_draws,
      threshold = threshold
    )

    heldout_D$predictions$D <- D_current

    prediction_list[[dd]] <-
      heldout_D$predictions

    metrics_D <- heldout_D$metrics

    #--------------------------------------------------------
    # Store summary results
    #--------------------------------------------------------

    result_D <- data.frame(
      D = D_current,
      ELBO_last = ELBO_last,
      ELBO_tail_mean = ELBO_tail_mean,
      ELBO_tail_sd = ELBO_tail_sd,
      ELBO_max = ELBO_max,
      ELBO_n = ELBO_n,
      AUC = metrics_D$AUC,
      Threshold = metrics_D$Threshold,
      Accuracy = metrics_D$Accuracy,
      Sensitivity = metrics_D$Sensitivity,
      Specificity = metrics_D$Specificity,
      Balanced_Accuracy =
        metrics_D$Balanced_Accuracy
    )

    results <- rbind(
      results,
      result_D
    )

    cat(
      "\nResults for D =",
      D_current,
      "\n"
    )

    print(result_D)

    #--------------------------------------------------------
    # Update RData fit file with ELBO and predictions
    #
    # This overwrites the preliminary file and creates one
    # complete file for this D.
    #--------------------------------------------------------

    save(
      fit_D,
      train_data_D,
      full_data_D,
      D_current,
      train_subjects,
      test_subjects,

      elbo_D,
      ELBO_last,
      ELBO_tail_mean,
      ELBO_tail_sd,
      ELBO_max,
      ELBO_n,

      heldout_D,
      metrics_D,
      result_D,

      file = fit_file,
      compress = TRUE
    )

    cat(
      "Complete Stan fit and results saved to:\n",
      fit_file,
      "\n"
    )

    #--------------------------------------------------------
    # Save running results after every D
    #--------------------------------------------------------

    save(
      results,
      elbo_list,
      prediction_list,
      fit_files,
      train_subjects,
      test_subjects,
      D_grid,
      file = file.path(
        save_dir,
        "D_selection_running_results.RData"
      ),
      compress = TRUE
    )

    # Remove large object before next D
    rm(fit_D)
    gc()
  }

  #==========================================================
  # Combine ELBO trajectories
  #==========================================================

  nonempty_elbo <- vapply(
    elbo_list,
    function(x) {
      is.data.frame(x) && nrow(x) > 0L
    },
    logical(1)
  )

  if (any(nonempty_elbo)) {

    elbo_all <- do.call(
      rbind,
      elbo_list[nonempty_elbo]
    )

    rownames(elbo_all) <- NULL

  } else {

    elbo_all <- data.frame(
      iteration = integer(),
      ELBO = numeric(),
      D = integer()
    )
  }

  #==========================================================
  # Combine held-out predictions
  #==========================================================

  nonempty_predictions <- vapply(
    prediction_list,
    function(x) {
      is.data.frame(x) && nrow(x) > 0L
    },
    logical(1)
  )

  if (any(nonempty_predictions)) {

    predictions_all <- do.call(
      rbind,
      prediction_list[nonempty_predictions]
    )

    rownames(predictions_all) <- NULL

  } else {

    predictions_all <- data.frame(
      subject_id = integer(),
      y_true = integer(),
      prob_ASD = numeric(),
      prob_median = numeric(),
      prob_l95 = numeric(),
      prob_u95 = numeric(),
      pred_class = integer(),
      D = integer()
    )
  }

  #==========================================================
  # Select D by stabilized ELBO
  #==========================================================

  valid_elbo <- is.finite(
    results$ELBO_tail_mean
  )

  if (any(valid_elbo)) {

    selected_D_ELBO <- results$D[
      valid_elbo
    ][
      which.max(
        results$ELBO_tail_mean[
          valid_elbo
        ]
      )
    ]

  } else {

    selected_D_ELBO <- NA_integer_
  }

  #==========================================================
  # Select D by held-out AUC
  #==========================================================

  valid_auc <- is.finite(
    results$AUC
  )

  if (any(valid_auc)) {

    selected_D_AUC <- results$D[
      valid_auc
    ][
      which.max(
        results$AUC[
          valid_auc
        ]
      )
    ]

  } else {

    selected_D_AUC <- NA_integer_
  }

  #==========================================================
  # Save final combined results
  #==========================================================

  save(
    results,
    elbo_all,
    predictions_all,
    selected_D_ELBO,
    selected_D_AUC,
    train_subjects,
    test_subjects,
    D_grid,
    fit_files,
    file = file.path(
      save_dir,
      "D_selection_final_results.RData"
    ),
    compress = TRUE
  )

  # Save CSV tables
  write.csv(
    results,
    file = file.path(
      save_dir,
      "D_selection_summary.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    elbo_all,
    file = file.path(
      save_dir,
      "D_selection_ELBO_trajectories.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    predictions_all,
    file = file.path(
      save_dir,
      "D_selection_predictions.csv"
    ),
    row.names = FALSE
  )

  #----------------------------------------------------------
  # Return results to R
  #----------------------------------------------------------

  list(
    results = results,
    elbo = elbo_all,
    predictions = predictions_all,
    selected_D_ELBO = selected_D_ELBO,
    selected_D_AUC = selected_D_AUC,
    train_subjects = train_subjects,
    test_subjects = test_subjects,
    fit_files = fit_files
  )
}


#============================================================
# Run the experiment: Example D=3,5,8,10,12
#============================================================
#-----------------------------D3---------------------------------
D_grid <- c(3)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/D3"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)




#-----------------------------D5---------------------------------
D_grid <- c(5)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/D5"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)

#--------------------------D8----------------------------------------
D_grid <- c(8)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/D8"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)

#------------------------------D10-------------------------------------
D_grid <- c(10)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/D10"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)

#------------------------------D12-------------------------------------
D_grid <- c(12)

save_dir_D <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/",
  "D_selection_first_split/D12"
)

D_selection <- run_single_fold_D_selection(
  stan_data_base = stan_data_base,
  folds = folds,
  D_grid = D_grid,
  stan_file = "STAN_Paper2_theta_Identity.stan",
  save_dir = save_dir_D,

  iter = 45000,
  grad_samples = 4,
  elbo_samples = 100,
  eval_elbo = 100,
  output_samples = 1000,

  max_prediction_draws = 100,
  tail_n = 5,
  threshold = 0.5,
  seed = 123
)




