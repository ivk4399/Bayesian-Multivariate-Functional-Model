# ============================================================================
# 05_elbo_dimension_selection.R
# Bayesian Multivariate Functional Model: Latent Dimension Selection
# ============================================================================
# PURPOSE
#   Compare candidate latent dimensions D = 3, 5, 8, 10, and 12 using one
#   fixed, subject-level training/held-out split (folds[[1]] is held out).
#   Fit the same Stan model to the same training participants at every D.
#   Summarize the terminal evidence lower bound (ELBO) and ASD-classification
#   performance for each dimension, computed BOTH
#     (a) within sample, for the training subjects of split 1 (Train_*), and
#     (b) out of sample, for the held-out subjects of fold 1   (Heldout_*).
#   NOTE: the previous version reported only (b); the prediction columns of
#   Table S2 in the manuscript therefore were held-out (fold 1) results.
#
# OUTPUT (ONE FILE ONLY)
#   results/elbow/D_selection_summary.csv
#   One row per D with ELBO_last, ELBO_tail_mean, ELBO_tail_sd, ELBO_max,
#   ELBO_n, n_train, n_heldout, and for each of Train_ and Heldout_:
#   AUC, Accuracy, Sensitivity, Specificity, Balanced_Accuracy.
#
# INPUTS (paths relative to repository root)
#   stan/STAN_file.stan
#   data/elbow/full_parsed.RData  (object: full_parsed)
#   data/elbow/folds.RData        (object: folds)
#   data/real/Data_all.RData     (original real-data source; optional here,
#                                since full_parsed contains Stan-ready data)
#
# METHODS
#   Mean-field ADVI: 45,000 iterations; grad_samples = 4;
#   elbo_samples = 100; eval_elbo = 100; output_samples = 1,000.
#   ELBO summaries use the final five logged ELBO evaluations.
#   Predictions use up to 100 posterior draws and a 0.5 threshold.
#   For BOTH training and held-out subjects, latent traits are estimated
#   conditional on the observed AU curves only (Eq. 4.2), using parameter
#   draws from the fit to the training subjects. For training subjects this
#   gives within-sample predictions (their curves and labels were used in
#   the fit); for held-out subjects it gives out-of-sample predictions.
#   Model selection by ELBO should be based on the TRAINING-only ELBO;
#   held-out classification metrics are supplementary, not selection inputs.
#
# OUTPUT MANAGEMENT
#   Intermediate Stan fits, console logs and predictions are held in memory
#   or temporary files, never written to results/elbow. Temporary logs are
#   deleted after execution. Only the final summary CSV is retained.
#
# RUN FROM REPOSITORY ROOT
#   source("scripts/05_elbo_dimension_selection.R")
# ============================================================================

suppressPackageStartupMessages({
  library(rstan)
  library(pROC)
})
rstan::rstan_options(auto_write = TRUE)
cores <- parallel::detectCores(logical = FALSE)
options(mc.cores = if (is.na(cores)) 1L else max(1L, cores))

# ---------------------------------------------------------------------------
# 1. Input and output paths
# ---------------------------------------------------------------------------
stan_file <- file.path("stan", "STAN_file.stan")
parsed_file <- file.path("data", "elbow", "full_parsed.RData")
folds_file <- file.path("data", "elbow", "folds.RData")
real_data_file <- file.path("data", "real", "Data_all.RData")
output_dir <- file.path("results", "elbow")
output_file <- file.path(output_dir, "D_selection_summary.csv")

for (path in c(stan_file, parsed_file, folds_file)) {
  if (!file.exists(path)) stop("Missing required input: ", path,
                               ". Run this script from the repository root.")
}
# Data_all.RData is an upstream source, not loaded because the prepared
# full_parsed object already supplies the variables used by this analysis.
if (!file.exists(real_data_file)) {
  message("Note: optional upstream file not found: ", real_data_file)
}

# Load RData objects into isolated environments to avoid overwriting globals.
load_named_object <- function(path, object_name) {
  e <- new.env(parent = baseenv())
  load(path, envir = e)
  if (!exists(object_name, envir = e, inherits = FALSE)) {
    stop("Expected object '", object_name, "' in ", path)
  }
  e[[object_name]]
}
full_parsed <- load_named_object(parsed_file, "full_parsed")
folds <- load_named_object(folds_file, "folds")

required_fields <- c("I", "N", "AU", "E", "ID", "Y_Curves", "ASD")
missing_fields <- setdiff(required_fields, names(full_parsed))
if (length(missing_fields)) {
  stop("full_parsed missing fields: ", paste(missing_fields, collapse = ", "))
}
stopifnot(
  length(full_parsed$ASD) == full_parsed$I,
  ncol(full_parsed$Y_Curves) == full_parsed$N,
  length(full_parsed$AU) == full_parsed$N,
  length(full_parsed$E) == full_parsed$N,
  length(full_parsed$ID) == full_parsed$N,
  all(full_parsed$ID %in% seq_len(full_parsed$I))
)
if (!is.list(folds) || length(folds) < 1L) stop("folds must be a nonempty list")

AU_names <- c("AU01", "AU02", "AU04", "AU05", "AU06", "AU07",
              "AU09", "AU10", "AU12", "AU14", "AU15", "AU17",
              "AU20", "AU23", "AU25", "AU26", "AU45")
Emotion_names <- c("Angry", "Happy", "Sad", "Surprised")
Time <- nrow(full_parsed$Y_Curves)

if (!all(full_parsed$AU %in% seq_along(AU_names))) stop("Invalid AU indices")
if (!all(full_parsed$E %in% seq_along(Emotion_names))) stop("Invalid emotion indices")
if (!all(full_parsed$ASD %in% c(0L, 1L))) stop("ASD must be coded 0/1")

# ---------------------------------------------------------------------------
# 2. Base Stan data (independent of latent dimension D)
# ---------------------------------------------------------------------------
stan_data_base <- list(
  I = full_parsed$I,
  N = full_parsed$N,
  K = length(AU_names),
  J = length(Emotion_names),
  Time = Time,
  AU = as.integer(full_parsed$AU),
  E = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),
  Y_Curves = full_parsed$Y_Curves,
  ASD = as.integer(full_parsed$ASD),
  I_T = diag(Time),
  alpha = 0.1,
  beta = 0.1
)

# ---------------------------------------------------------------------------
# 3. Helper functions adapted from the supplied analysis script
# ---------------------------------------------------------------------------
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
    stop("The evaluated subjects must contain both classes.")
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
#11. Predict a set of subjects (training OR held-out) from one fit
#    `post` is rstan::extract(fit, permuted = TRUE), extracted once per D.
#    Subject IDs index the FULL data (full_data_D), not the training subset.
#------------------------------------------------------------------------

predict_subjects <- function(post,
                             full_data_D,
                             subjects,
                             label = "subjects",
                             max_draws = 100L,
                             threshold = 0.5) {

  predictions <- data.frame(
    subject_id = subjects,
    y_true = full_data_D$ASD[subjects],
    prob_ASD = NA_real_,
    prob_median = NA_real_,
    prob_l95 = NA_real_,
    prob_u95 = NA_real_
  )

  for (m in seq_along(subjects)) {

    subject_id <- subjects[m]

    cat("Predicting", label, "subject", m, "of", length(subjects),
        "(ID =", subject_id, ")\n")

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

  predictions$pred_class <- ifelse(predictions$prob_ASD >= threshold, 1L, 0L)

  metrics <- compute_binary_metrics(
    y_true = predictions$y_true,
    probability = predictions$prob_ASD,
    threshold = threshold
  )

  list(predictions = predictions, metrics = metrics)
}

# Flatten a metrics list into prefixed one-row data frame columns.
metrics_row <- function(metrics, prefix) {
  out <- data.frame(
    AUC = metrics$AUC,
    Accuracy = metrics$Accuracy,
    Sensitivity = metrics$Sensitivity,
    Specificity = metrics$Specificity,
    Balanced_Accuracy = metrics$Balanced_Accuracy
  )
  names(out) <- paste0(prefix, names(out))
  out
}


# ---------------------------------------------------------------------------
# 4. Fixed split and candidate dimensions
# ---------------------------------------------------------------------------
D_grid <- c(3L, 5L, 8L, 10L, 12L)
test_subjects <- sort(unique(as.integer(folds[[1L]])))
train_subjects <- setdiff(seq_len(stan_data_base$I), test_subjects)
if (!length(test_subjects) || !length(train_subjects)) stop("Invalid fold 1")
if (anyNA(test_subjects) || any(!test_subjects %in% seq_len(stan_data_base$I))) {
  stop("Fold 1 contains invalid subject IDs")
}
if (length(unique(stan_data_base$ASD[test_subjects])) != 2L) {
  stop("Held-out fold 1 must include both ASD and NT subjects")
}
cat("Fixed training subjects:", length(train_subjects), "\n")
cat("Fixed held-out subjects:", length(test_subjects), "\n")
cat("Training group counts:\n"); print(table(stan_data_base$ASD[train_subjects]))
cat("Held-out group counts:\n"); print(table(stan_data_base$ASD[test_subjects]))

# ---------------------------------------------------------------------------
# 5. Fit each dimension and build one combined summary
# ---------------------------------------------------------------------------
# A local scope ensures temporary console logs are cleaned up even on error.
D_selection_summary <- local({
  temporary_dir <- tempfile("elbo_selection_")
  dir.create(temporary_dir, recursive = TRUE)
  on.exit(unlink(temporary_dir, recursive = TRUE, force = TRUE), add = TRUE)

  # Compile once; only the dimension-specific data list changes.
  stan_mod <- rstan::stan_model(file = stan_file)
  rows <- vector("list", length(D_grid))

  for (ii in seq_along(D_grid)) {
    D_current <- D_grid[ii]
    cat("\n====================================================\n")
    cat("Fitting latent dimension D =", D_current, "\n")
    cat("====================================================\n")

    full_data_D <- make_stan_data_D(stan_data_base, D_current)
    train_data_D <- subset_stan_data_subjects(full_data_D, train_subjects)
    console_file <- file.path(temporary_dir, paste0("VB_console_D", D_current, ".txt"))

    # Fit ADVI on training subjects only. No fit or posterior sample file is
    # saved to the repository; the temporary console log provides ELBO values.
    fit_D <- run_vb_capture_output(
      stan_mod = stan_mod,
      stan_data = train_data_D,
      console_file = console_file,
      # rstan::vb() must write its draws to a CSV it can read back; passing
      # NULL fails ("'csvfile' must be of length 1"). Use the temporary
      # directory, which is deleted when this block exits.
      sample_file = file.path(temporary_dir, paste0("VB_draws_D", D_current, ".csv")),
      iter = 45000,
      grad_samples = 4,
      elbo_samples = 100,
      eval_elbo = 100,
      output_samples = 1000,
      seed = 123 + D_current
    )

    # Extract and summarize the final five logged ELBO evaluations.
    elbo_D <- extract_elbo_trajectory(console_file)
    if (!nrow(elbo_D)) {
      stop("No ELBO trajectory could be parsed for D = ", D_current,
           ". Check RStan console output and the ELBO parsing format.")
    }
    tail_values <- tail(elbo_D$ELBO, min(5L, nrow(elbo_D)))

    # Extract posterior draws once and use them for both subject sets.
    post_D <- rstan::extract(fit_D, permuted = TRUE)

    # (a) Within-sample: training subjects of split 1.
    train_pred_D <- predict_subjects(
      post = post_D,
      full_data_D = full_data_D,
      subjects = train_subjects,
      label = "training",
      max_draws = 100L,
      threshold = 0.5
    )

    # (b) Out-of-sample: held-out subjects of fold 1.
    heldout_D <- predict_subjects(
      post = post_D,
      full_data_D = full_data_D,
      subjects = test_subjects,
      label = "held-out",
      max_draws = 100L,
      threshold = 0.5
    )

    rows[[ii]] <- cbind(
      data.frame(
        D = D_current,
        ELBO_last = tail(elbo_D$ELBO, 1L),
        ELBO_tail_mean = mean(tail_values),
        ELBO_tail_sd = if (length(tail_values) > 1L) sd(tail_values) else NA_real_,
        ELBO_max = max(elbo_D$ELBO),
        ELBO_n = nrow(elbo_D),
        n_train = length(train_subjects),
        n_heldout = length(test_subjects)
      ),
      metrics_row(train_pred_D$metrics, "Train_"),
      metrics_row(heldout_D$metrics, "Heldout_")
    )
    print(rows[[ii]])
    rm(fit_D, post_D, train_pred_D, heldout_D, full_data_D, train_data_D, elbo_D)
    invisible(gc())
  }
  do.call(rbind, rows)
})

# ---------------------------------------------------------------------------
# 6. Export exactly ONE publication-ready CSV
# ---------------------------------------------------------------------------
D_selection_summary <- D_selection_summary[order(D_selection_summary$D), , drop = FALSE]
rownames(D_selection_summary) <- NULL
if (nrow(D_selection_summary) != length(D_grid) ||
    !identical(D_selection_summary$D, D_grid)) {
  stop("The dimension-selection summary is incomplete")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(D_selection_summary, file = output_file, row.names = FALSE, na = "")

# ELBO is a training-only selection criterion; larger (less negative) is better.
selected_D_ELBO <- D_selection_summary$D[
  which.max(D_selection_summary$ELBO_tail_mean)
]
cat("\nSaved final summary:", output_file, "\n")
cat("Selected dimension by training ELBO tail mean:", selected_D_ELBO, "\n")
print(D_selection_summary)

cat("\nTable S2 columns: use Train_* for within-sample predictions on the",
    "training partition D(-1); Heldout_* reproduces the previous (fold 1) values.\n")
