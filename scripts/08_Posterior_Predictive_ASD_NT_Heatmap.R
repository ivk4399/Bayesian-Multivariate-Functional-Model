# =============================================================================
# 07_Posterior_Predictive_ASD_NT_Heatmap.R
# Fit the D=8 Bayesian multivariate functional model and create one heatmap.
#
# Run from the repository root:
#   Rscript scripts/06_Posterior_Predictive_ASD_NT_Heatmap.R
#
# INPUTS (no saved Stan fit required):
#   stan/STAN_file.stan                 Stan model source
#   data/coverage/full_parsed.RData    preprocessed trajectories and metadata
#
# OUTPUT:
#   results/Coverage/Posterior_predictive_ASD_NT_difference_heatmap.png
#
# Fitting: mean-field variational Bayes, 45,000 iterations, 1,000 draws.
# The plotted quantity is a time-averaged posterior predictive difference
# between simulated ASD and NT group-mean AU intensities, on the 0-5 scale.
# Asterisk: 95% pointwise posterior predictive interval for the time-averaged
# difference excludes zero. This is not a diagnostic validation metric.
# Large model fits, posterior draws, and participant-level data are not saved.
# =============================================================================

suppressPackageStartupMessages({
  library(rstan)
  library(dplyr)
  library(ggplot2)
})

rstan::rstan_options(auto_write = TRUE)
set.seed(123)

repo_root <- getwd()
first_existing <- function(paths) {
  found <- paths[file.exists(paths)]
  if (!length(found)) stop("Missing required file. Checked: ", paste(paths, collapse = ", "))
  found[1]
}
stan_file <- first_existing(file.path(repo_root, c(
  "stan/STAN_file.stan"
)))
data_file <- first_existing(file.path(repo_root, c(
  "data/coverage/full_parsed.RData"
)))
out_dir <- file.path(repo_root, "results", "Coverage")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load the RData file directly (no RDS files required).
data_env <- new.env(parent = globalenv())
loaded_objects <- load(data_file, envir = data_env)
message("Objects loaded from RData: ", paste(loaded_objects, collapse = ", "))
if (!exists("full_parsed", envir = data_env, inherits = FALSE)) {
  stop("RData must contain an object named full_parsed. Found: ",
       paste(loaded_objects, collapse = ", "))
}
full_parsed <- data_env$full_parsed
rm(data_env)

required <- c("I", "N", "Y_Curves", "AU", "E", "ID", "ASD")
if (!all(required %in% names(full_parsed))) {
  stop("Missing full_parsed fields: ",
       paste(setdiff(required, names(full_parsed)), collapse = ", "))
}
D <- 8L
Time <- nrow(full_parsed$Y_Curves)
stan_data <- list(
  I = as.integer(full_parsed$I), N = as.integer(full_parsed$N),
  K = 17L, J = 4L, Time = as.integer(Time), D = D,
  AU = as.integer(full_parsed$AU), E = as.integer(full_parsed$E),
  ID = as.integer(full_parsed$ID),
  Y_Curves = as.matrix(full_parsed$Y_Curves),
  ASD = as.integer(full_parsed$ASD),
  I_T = diag(Time), I_D = diag(D), O_D = rep(0, D),
  I_D_4 = 4 * diag(D), alpha = 0.1, beta = 0.1,
  shrI_D = diag(1e-4, D)
)
stopifnot(
  ncol(stan_data$Y_Curves) == stan_data$N,
  length(stan_data$ASD) == stan_data$I,
  length(stan_data$ID) == stan_data$N,
  length(stan_data$AU) == stan_data$N,
  length(stan_data$E) == stan_data$N,
  all(stan_data$ID %in% seq_len(stan_data$I)),
  all(stan_data$AU %in% seq_len(stan_data$K)),
  all(stan_data$E %in% seq_len(stan_data$J))
)

message("Compiling Stan model: ", stan_file)
stan_model <- rstan::stan_model(file = stan_file)
message("Fitting full D=8 model with mean-field variational Bayes...")
fit_D8 <- rstan::vb(
  stan_model, data = stan_data, algorithm = "meanfield",
  iter = 45000, grad_samples = 4, eval_elbo = 200,
  output_samples = 1000, seed = 123
)

#===============================================================
#                 Emotion and AU labels
#===============================================================

Emotion_names <- c(
  "Angry",
  "Happy",
  "Sad",
  "Surprised"
)

AU_names <- c(
  "AU01", "AU02", "AU04", "AU05", "AU06", "AU07",
  "AU09", "AU10", "AU12", "AU14", "AU15", "AU17",
  "AU20", "AU23", "AU25", "AU26", "AU45"
)

# Dimension checks are performed after PPC_array is generated.



#1. Extract posterior draws===================================
#===============================================================

post <- rstan::extract(
  fit_D8,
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




#==============================================================
#                  Transformation functions
#==============================================================

c_offset <- 0.01

inverse_AU_transform <- function(x, c = 0.01) {

  y <- (5 + 2 * c) * plogis(x) - c

  # Correct tiny numerical deviations outside [0,5]
  pmin(pmax(y, 0), 5)
}


#============================================================
#  Function to generate latent traits stratified by replicated ASD status
#============================================================

generate_theta_by_ASD <- function(
    alpha0,
    alpha_lr,
    n_NT,
    n_ASD,
    batch_size = 1000
) {

  D <- length(alpha_lr)

  theta_NT  <- matrix(numeric(0), nrow = 0, ncol = D)
  theta_ASD <- matrix(numeric(0), nrow = 0, ncol = D)

  while (
    nrow(theta_NT) < n_NT ||
    nrow(theta_ASD) < n_ASD
  ) {

    # Generate new latent traits
    theta_candidate <- matrix(
      rnorm(batch_size * D),
      nrow = batch_size,
      ncol = D
    )

    # Replicated ASD probabilities
    logit_candidate <- as.numeric(
      alpha0 + theta_candidate %*% alpha_lr
    )

    p_candidate <- plogis(logit_candidate)

    # Replicated ASD status
    ASD_candidate <- rbinom(
      batch_size,
      size = 1,
      prob = p_candidate
    )

    if (nrow(theta_NT) < n_NT) {

      theta_NT <- rbind(
        theta_NT,
        theta_candidate[ASD_candidate == 0, , drop = FALSE]
      )
    }

    if (nrow(theta_ASD) < n_ASD) {

      theta_ASD <- rbind(
        theta_ASD,
        theta_candidate[ASD_candidate == 1, , drop = FALSE]
      )
    }
  }

  list(
    NT = theta_NT[
      seq_len(n_NT),
      ,
      drop = FALSE
    ],

    ASD = theta_ASD[
      seq_len(n_ASD),
      ,
      drop = FALSE
    ]
  )
}

#=============================================================
#             Posterior predictive group-average curves
#=============================================================

generate_group_PPC <- function(
    post,
    n_NT,
    n_ASD,
    max_draws = 200,
    c_offset = 0.01,
    seed = 123
) {

  set.seed(seed)

  S_total <- dim(post$F)[1]
  Time    <- dim(post$F)[2]
  D       <- dim(post$F)[3] - 1
  J       <- dim(post$ksi)[2]
  K       <- dim(post$ksi)[4]

  # Select evenly spaced posterior draws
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

  # Output dimensions:
  # posterior draw x group x emotion x AU x time
  PPC_array <- array(
    NA_real_,
    dim = c(
      n_use,
      2,
      J,
      K,
      Time
    ),
    dimnames = list(
      Draw = seq_len(n_use),
      Group = c("NT", "ASD"),
      Emotion = seq_len(J),
      AU = seq_len(K),
      Time = seq_len(Time)
    )
  )

  for (ss in seq_along(draw_indices)) {

    s <- draw_indices[ss]

    if (ss %% 10 == 0) {
      message(
        "Processing posterior draw ",
        ss,
        " of ",
        n_use
      )
    }

    #----------------------------------------------------------
    # Posterior global parameters
    #----------------------------------------------------------

    F0_s <- post$F[
      s,
      ,
      1
    ]

    Fstar_s <- post$F[
      s,
      ,
      2:(D + 1),
      drop = FALSE
    ]

    Fstar_s <- matrix(
      Fstar_s,
      nrow = Time,
      ncol = D
    )

    sigma_lambda_s <- post$sigma_lambda[s]
    sigma_y_s      <- post$sigma_y[s]

    alpha0_s  <- post$alpha0[s]
    alpha_lr_s <- post$alpha_lr[
      s,
      ,
      drop = TRUE
    ]

    #----------------------------------------------------------
    # Generate new theta and replicated ASD status
    #----------------------------------------------------------

    theta_groups <- generate_theta_by_ASD(
      alpha0 = alpha0_s,
      alpha_lr = alpha_lr_s,
      n_NT = n_NT,
      n_ASD = n_ASD
    )

    #----------------------------------------------------------
    # Generate replicated curves
    #----------------------------------------------------------

    for (g in c("NT", "ASD")) {

      group_index <- ifelse(g == "NT", 1, 2)

      theta_g <- theta_groups[[g]]
      n_g <- nrow(theta_g)

      # theta_g is n_g x D
      # transpose to D x n_g
      theta_g_t <- t(theta_g)

      for (j in seq_len(J)) {

        for (k in seq_len(K)) {

          ksi_jk_s <- post$ksi[
            s,
            j,
            ,
            k,
            drop = TRUE
          ]

          B_jk_s <- post$array_of_matrices[
            s,
            j,
            k,
            ,
            ,
            drop = TRUE
          ]

          B_jk_s <- matrix(
            B_jk_s,
            nrow = D,
            ncol = D
          )

          #----------------------------------------------------
          # Latent score means for all replicated subjects
          #
          # D x n_g
          #----------------------------------------------------

          mu_lambda <- matrix(
            ksi_jk_s,
            nrow = D,
            ncol = n_g
          ) +
            B_jk_s %*% theta_g_t

          #----------------------------------------------------
          # Generate replicated latent scores
          #----------------------------------------------------

          lambda_rep <- mu_lambda +
            matrix(
              rnorm(
                D * n_g,
                mean = 0,
                sd = sigma_lambda_s
              ),
              nrow = D,
              ncol = n_g
            )

          #----------------------------------------------------
          # Generate mean functions
          #
          # Time x n_g
          #----------------------------------------------------

          mu_rep <- matrix(
            F0_s,
            nrow = Time,
            ncol = n_g
          ) +
            Fstar_s %*% lambda_rep

          #----------------------------------------------------
          # Generate replicated transformed trajectories
          #----------------------------------------------------

          Y_rep_transformed <- mu_rep +
            matrix(
              rnorm(
                Time * n_g,
                mean = 0,
                sd = sigma_y_s
              ),
              nrow = Time,
              ncol = n_g
            )

          #----------------------------------------------------
          # Back-transform each subject before averaging
          #----------------------------------------------------

          Y_rep_original <- inverse_AU_transform(
            Y_rep_transformed,
            c = c_offset
          )

          # Group-average replicated curve
          PPC_array[
            ss,
            group_index,
            j,
            k,
          ] <- rowMeans(
            Y_rep_original,
            na.rm = TRUE
          )
        }
      }
    }
  }

  list(
    PPC_array = PPC_array,
    draw_indices = draw_indices
  )
}

#==============================================================
#               Run the posterior predictive simulation
#===============================================================
full_parsed$Time <- nrow(full_parsed$Y_Curves)

n_NT  <- sum(full_parsed$ASD == 0)
n_ASD <- sum(full_parsed$ASD == 1)

n_NT
n_ASD

ppc_results <- generate_group_PPC(
  post = post,
  n_NT = n_NT,
  n_ASD = n_ASD,
  max_draws = 1000,
  c_offset = 0.01,
  seed = 123
)

PPC_array <- ppc_results$PPC_array
stopifnot(length(Emotion_names) == dim(PPC_array)[3],
          length(AU_names) == dim(PPC_array)[4])

dim(PPC_array)


#===============================================================
#      Posterior predictive ASD - NT difference curves
#===============================================================

# Dimensions:
# draw x emotion x AU x time
difference_array <- PPC_array[, "ASD", , , , drop = FALSE] -
                    PPC_array[, "NT",  , , , drop = FALSE]

# Remove the redundant group dimension
difference_array <- array(
  difference_array,
  dim = c(
    dim(PPC_array)[1],
    dim(PPC_array)[3],
    dim(PPC_array)[4],
    dim(PPC_array)[5]
  ),
  dimnames = list(
    Draw = seq_len(dim(PPC_array)[1]),
    Emotion = Emotion_names,
    AU = AU_names,
    Time = seq_len(dim(PPC_array)[5])
  )
)

dim(difference_array)

# Expected:
# number of posterior draws x 4 emotions x 17 AUs x 232 time points

#===============================================================
#            Calculate observed group-average trajectories
#===============================================================

calculate_observed_group_curves <- function(
    full_parsed,
    c_offset = 0.01
) {

  Time <- nrow(full_parsed$Y_Curves)
  J <- max(full_parsed$E)
  K <- max(full_parsed$AU)

  observed_array <- array(
    NA_real_,
    dim = c(
      2,
      J,
      K,
      Time
    ),
    dimnames = list(
      Group = c("NT", "ASD"),
      Emotion = seq_len(J),
      AU = seq_len(K),
      Time = seq_len(Time)
    )
  )

  for (g in 0:1) {

    group_name <- ifelse(g == 0, "NT", "ASD")

    for (j in seq_len(J)) {

      for (k in seq_len(K)) {

        selected_columns <- which(
          full_parsed$E == j &
            full_parsed$AU == k &
            full_parsed$ASD[
              full_parsed$ID
            ] == g
        )

        if (length(selected_columns) == 0) {
          next
        }

        Y_selected_transformed <-
          full_parsed$Y_Curves[
            ,
            selected_columns,
            drop = FALSE
          ]

        # Back-transform every individual curve first
        Y_selected_original <- inverse_AU_transform(
          Y_selected_transformed,
          c = c_offset
        )

        observed_array[
          group_name,
          j,
          k,
        ] <- rowMeans(
          Y_selected_original,
          na.rm = TRUE
        )
      }
    }
  }

  observed_array
}

observed_array <- calculate_observed_group_curves(
  full_parsed = full_parsed,
  c_offset = c_offset
)

#===============================================================
#             Observed ASD - NT difference curves
#===============================================================

observed_difference_array <-
  observed_array["ASD", , , , drop = FALSE] -
  observed_array["NT",  , , , drop = FALSE]

observed_difference_array <- array(
  observed_difference_array,
  dim = c(
    dim(observed_array)[2],
    dim(observed_array)[3],
    dim(observed_array)[4]
  ),
  dimnames = list(
    Emotion = Emotion_names,
    AU = AU_names,
    Time = seq_len(dim(observed_array)[4])
  )
)

dim(observed_difference_array)


#===============================================================
#             Pointwise posterior inference
#===============================================================

summarize_pointwise_differences <- function(
    difference_array,
    observed_difference_array,
    Emotion_names,
    AU_names
) {

  S    <- dim(difference_array)[1]
  J    <- dim(difference_array)[2]
  K    <- dim(difference_array)[3]
  Time <- dim(difference_array)[4]

  result_list <- vector(
    "list",
    J * K
  )

  counter <- 1

  for (j in seq_len(J)) {

    for (k in seq_len(K)) {

      # draws x time
      delta_jk <- difference_array[
        ,
        j,
        k,
        ,
        drop = FALSE
      ]

      delta_jk <- matrix(
        delta_jk,
        nrow = S,
        ncol = Time
      )

      result_list[[counter]] <- data.frame(
        Emotion = Emotion_names[j],
        AU = AU_names[k],
        Time = seq_len(Time),

        Posterior_Mean = apply(
          delta_jk,
          2,
          mean,
          na.rm = TRUE
        ),

        Posterior_SD = apply(
          delta_jk,
          2,
          sd,
          na.rm = TRUE
        ),

        CrI_Lower = apply(
          delta_jk,
          2,
          quantile,
          probs = 0.025,
          na.rm = TRUE
        ),

        CrI_Upper = apply(
          delta_jk,
          2,
          quantile,
          probs = 0.975,
          na.rm = TRUE
        ),

        Probability_ASD_Greater = apply(
          delta_jk,
          2,
          function(x) mean(x > 0, na.rm = TRUE)
        ),

        Probability_NT_Greater = apply(
          delta_jk,
          2,
          function(x) mean(x < 0, na.rm = TRUE)
        ),

        Observed_Difference =
          observed_difference_array[
            j,
            k,
          ]
      )

      counter <- counter + 1
    }
  }

  bind_rows(result_list) %>%
    mutate(
      Credible_Difference = case_when(
        CrI_Lower > 0 ~ "ASD > NT",
        CrI_Upper < 0 ~ "NT > ASD",
        TRUE ~ "Interval includes zero"
      )
    )
}

pointwise_difference_results <-
  summarize_pointwise_differences(
    difference_array = difference_array,
    observed_difference_array = observed_difference_array,
    Emotion_names = Emotion_names,
    AU_names = AU_names
  )

head(pointwise_difference_results)

#===============================================================
# Time-averaged posterior group differences for all AU-emotions
#===============================================================

summarize_overall_group_differences <- function(
    difference_array,
    observed_difference_array,
    Emotion_names,
    AU_names
) {

  S <- dim(difference_array)[1]
  J <- dim(difference_array)[2]
  K <- dim(difference_array)[3]

  result_list <- vector(
    "list",
    J * K
  )

  counter <- 1

  for (j in seq_len(J)) {

    for (k in seq_len(K)) {

      # Posterior draws x time
      delta_jk <- difference_array[
        ,
        j,
        k,
        ,
        drop = FALSE
      ]

      delta_jk <- matrix(
        delta_jk,
        nrow = S
      )

      # Signed mean difference for every posterior draw
      signed_difference_draws <- rowMeans(
        delta_jk,
        na.rm = TRUE
      )

      # Mean absolute difference for every posterior draw
      absolute_difference_draws <- rowMeans(
        abs(delta_jk),
        na.rm = TRUE
      )

      # Maximum absolute difference for every posterior draw
      maximum_difference_draws <- apply(
        abs(delta_jk),
        1,
        max,
        na.rm = TRUE
      )

      observed_signed_difference <- mean(
        observed_difference_array[j, k, ],
        na.rm = TRUE
      )

      observed_absolute_difference <- mean(
        abs(observed_difference_array[j, k, ]),
        na.rm = TRUE
      )

      result_list[[counter]] <- data.frame(
        Emotion = Emotion_names[j],
        AU = AU_names[k],

        # Signed ASD - NT difference
        Mean_Difference = mean(
          signed_difference_draws,
          na.rm = TRUE
        ),

        SD_Difference = sd(
          signed_difference_draws,
          na.rm = TRUE
        ),

        Median_Difference = median(
          signed_difference_draws,
          na.rm = TRUE
        ),

        CrI_Lower = quantile(
          signed_difference_draws,
          probs = 0.025,
          na.rm = TRUE
        ),

        CrI_Upper = quantile(
          signed_difference_draws,
          probs = 0.975,
          na.rm = TRUE
        ),

        Probability_ASD_Greater = mean(
          signed_difference_draws > 0,
          na.rm = TRUE
        ),

        Probability_NT_Greater = mean(
          signed_difference_draws < 0,
          na.rm = TRUE
        ),

        # Magnitude regardless of direction
        Mean_Absolute_Difference = mean(
          absolute_difference_draws,
          na.rm = TRUE
        ),

        Absolute_CrI_Lower = quantile(
          absolute_difference_draws,
          probs = 0.025,
          na.rm = TRUE
        ),

        Absolute_CrI_Upper = quantile(
          absolute_difference_draws,
          probs = 0.975,
          na.rm = TRUE
        ),

        Mean_Maximum_Difference = mean(
          maximum_difference_draws,
          na.rm = TRUE
        ),

        Observed_Mean_Difference =
          observed_signed_difference,

        Observed_Absolute_Difference =
          observed_absolute_difference
      )

      counter <- counter + 1
    }
  }

  bind_rows(result_list) %>%
    mutate(
      Direction = case_when(
        CrI_Lower > 0 ~ "ASD > NT",
        CrI_Upper < 0 ~ "NT > ASD",
        TRUE ~ "Uncertain"
      ),

      Strong_Posterior_Evidence = case_when(
        Probability_ASD_Greater >= 0.975 ~ "ASD > NT",
        Probability_ASD_Greater <= 0.025 ~ "NT > ASD",
        TRUE ~ "No strong directional evidence"
      )
    ) %>%
    arrange(
      desc(Mean_Absolute_Difference)
    )
}

group_difference_results <-
  summarize_overall_group_differences(
    difference_array = difference_array,
    observed_difference_array = observed_difference_array,
    Emotion_names = Emotion_names,
    AU_names = AU_names
  )

group_difference_results


heatmap_data <-
  group_difference_results %>%
  mutate(
    Emotion = factor(
      Emotion,
      levels = Emotion_names
    ),

    AU = factor(
      AU,
      levels = rev(AU_names)
    )
  )


#Mark heat-map cells with credible differences===============

#============================================================

heatmap_data <-
  heatmap_data %>%
  mutate(
    Significance_Label = case_when(
      CrI_Lower > 0 ~ "*",
      CrI_Upper < 0 ~ "*",
      TRUE ~ ""
    ),

    Cell_Label = paste0(
      sprintf("%.2f", Mean_Difference),
      Significance_Label
    )
  )

p_group_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = Emotion,
    y = AU,
    fill = Mean_Difference
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +

  geom_text(
    aes(label = Cell_Label),
    size = 3
  ) +

  scale_fill_gradient2(
    midpoint = 0,
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    name = "ASD - NT"
  ) +

  labs(
    title = "Posterior predictive ASD–NT differences",
    subtitle = "Time-averaged differences in predicted AU intensity",
    x = "Emotion",
    y = "Action unit") +

  theme_bw(base_size = 11) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    panel.grid = element_blank(),

    legend.position = "right",

    # Center the caption
    plot.caption.position = "plot",

    plot.caption = element_text(
      hjust = 0.5,
      size = 9,
      margin = margin(t = 10)
    )
  )

print(p_group_heatmap)

ggsave(
  filename = file.path(
    out_dir,
    "Posterior_predictive_ASD_NT_difference_heatmap.png"
  ),
  plot = p_group_heatmap,
  width = 8,
  height = 8,
  dpi = 600,
  bg = "white"
)


message("Saved heatmap: ", file.path(out_dir, "Posterior_predictive_ASD_NT_difference_heatmap.png"))
