# 08 Latent Importance
# Extracted from the submitted Code.Rmd with analysis logic preserved.
# Machine-specific quoted paths were replaced with relative locations.
# IMPORTANT: requires the original Stan model, private input files, and manual
# review of concatenated Windows paths / run order; see docs/REPRODUCIBILITY_AUDIT.md.
# Run from repository root. Outputs are written to results/.

#======================================================================
# INTERPRETATION OF IMPORTANT LATENT DIMENSIONS FOR THE D = 8 MODEL
#
# For important alpha_d coefficients, identify emotion-AU combinations
# having the largest values of
#
#       sum_{r = 1}^D B_jk[r, d]^2
#
# Important dimensions from alpha posterior summaries:
#       d = 3, 6, 7, 8
#
# Stan posterior array:
# post$array_of_matrices has dimensions:
# posterior draws x emotions x AUs x rows x columns
# 1000 x 4 x 17 x 8 x 8
#======================================================================


#======================================================================
# 1. Load packages
#======================================================================

library(rstan)
library(dplyr)
library(tidyr)
library(ggplot2)
library(knitr)
library(kableExtra)


#======================================================================
# 2. Define AU and emotion labels
#======================================================================

AU_names <- c(
  "AU01", "AU02", "AU04", "AU05", "AU06", "AU07", "AU09",
  "AU10", "AU12", "AU14", "AU15", "AU17", "AU20", "AU23",
  "AU25", "AU26", "AU45"
)

Emotion_names <- c(
  "Angry",
  "Happy",
  "Sad",
  "Surprised"
)


#======================================================================
# 3. Specify input and output locations
#======================================================================

fit_file <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/Main_Tables/",
  "STAN_FIT/fit_D8.RData"
)

out_dir <- paste0(
  file.path("results", ""),
  "Kids_Joint/Paper2/R Code/Results/Main_Tables/",
  "STAN_FIT/D8_Interpretation/Final_Code"
)

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


#======================================================================
# 4. Load the D = 8 Stan fit
#======================================================================

load(fit_file)

# The saved object should be called fit_D8.
if (!exists("fit_D8")) {
  stop(
    "The object fit_D8 was not found after loading the fit file."
  )
}


#======================================================================
# 5. Extract posterior draws
#======================================================================

post <- rstan::extract(
  fit_D8,
  pars = c(
    "array_of_matrices",
    "alpha0",
    "alpha_lr",
    "F"
  ),
  permuted = TRUE
)

if (!"array_of_matrices" %in% names(post)) {
  stop(
    "array_of_matrices was not found in the extracted posterior draws."
  )
}

B_draws <- post$array_of_matrices

print(dim(B_draws))

# Expected:
# 1000    4   17    8    8
#
# Dimensions:
# 1 = posterior draw
# 2 = emotion j
# 3 = AU k
# 4 = matrix row r
# 5 = latent-trait column d


#======================================================================
# 6. Check posterior dimensions
#======================================================================

if (length(dim(B_draws)) != 5) {
  stop(
    paste(
      "array_of_matrices should have five dimensions:",
      "draw x emotion x AU x row x column."
    )
  )
}

S <- dim(B_draws)[1]
J <- dim(B_draws)[2]
K <- dim(B_draws)[3]
D_row <- dim(B_draws)[4]
D_col <- dim(B_draws)[5]

if (J != length(Emotion_names)) {
  stop(
    "The number of emotions in B_draws does not match Emotion_names."
  )
}

if (K != length(AU_names)) {
  stop(
    "The number of AUs in B_draws does not match AU_names."
  )
}

if (D_row != D_col) {
  stop(
    "Each array_of_matrices element should be a square D x D matrix."
  )
}

D <- D_col

cat("\nNumber of posterior draws:", S, "\n")
cat("Number of emotions:", J, "\n")
cat("Number of AUs:", K, "\n")
cat("Latent dimension D:", D, "\n")


#======================================================================
# 7. Define important latent dimensions
#======================================================================

important_dims <- c(3, 6, 7, 8)

if (any(important_dims > D)) {
  stop(
    "At least one requested latent dimension exceeds the fitted D."
  )
}


#======================================================================
# 8. Function to calculate posterior loading importance
#======================================================================
#
# For each posterior draw s, emotion j, AU k, and important
# dimension d, calculate:
#
# importance[s,j,k,d] =
#       sum_{r=1}^D B[s,j,k,r,d]^2
#
# This uses the entire d-th column of B_jk.
#
# It is preferable to calculate the squared norm separately for
# every posterior draw and then summarize it. This retains posterior
# uncertainty. It is not equivalent to squaring only the posterior
# mean of B.
#======================================================================

calculate_B_importance <- function(
    B_draws,
    important_dims,
    AU_names,
    Emotion_names
) {

  S <- dim(B_draws)[1]
  J <- dim(B_draws)[2]
  K <- dim(B_draws)[3]
  D <- dim(B_draws)[4]

  results <- vector(
    mode = "list",
    length = length(important_dims) * J * K
  )

  counter <- 1

  for (d in important_dims) {

    for (j in seq_len(J)) {

      for (k in seq_len(K)) {

        # Extract the d-th column of B_jk across all posterior draws.
        #
        # Result:
        # S posterior draws x D matrix rows
        B_column_draws <- B_draws[
          ,
          j,
          k,
          seq_len(D),
          d,
          drop = FALSE
        ]

        B_column_draws <- matrix(
          B_column_draws,
          nrow = S,
          ncol = D
        )

        # Posterior-draw-specific squared Euclidean norm
        importance_draws <- rowSums(
          B_column_draws^2
        )

        # Determine which row of the column has the largest
        # posterior mean absolute loading.
        row_mean <- colMeans(
          B_column_draws,
          na.rm = TRUE
        )

        row_mean_abs <- colMeans(
          abs(B_column_draws),
          na.rm = TRUE
        )

        dominant_row <- which.max(row_mean_abs)

        results[[counter]] <- data.frame(
          Latent_Dimension = d,
          Emotion_Index = j,
          Emotion = Emotion_names[j],
          AU_Index = k,
          AU = AU_names[k],

          Importance_Mean = mean(
            importance_draws,
            na.rm = TRUE
          ),

          Importance_SD = sd(
            importance_draws,
            na.rm = TRUE
          ),

          Importance_Median = median(
            importance_draws,
            na.rm = TRUE
          ),

          Importance_Q2.5 = as.numeric(
            quantile(
              importance_draws,
              probs = 0.025,
              na.rm = TRUE
            )
          ),

          Importance_Q25 = as.numeric(
            quantile(
              importance_draws,
              probs = 0.25,
              na.rm = TRUE
            )
          ),

          Importance_Q75 = as.numeric(
            quantile(
              importance_draws,
              probs = 0.75,
              na.rm = TRUE
            )
          ),

          Importance_Q97.5 = as.numeric(
            quantile(
              importance_draws,
              probs = 0.975,
              na.rm = TRUE
            )
          ),

          Dominant_Row = dominant_row,

          Dominant_Loading_Mean = row_mean[
            dominant_row
          ],

          Dominant_Loading_Mean_Abs = row_mean_abs[
            dominant_row
          ],

          stringsAsFactors = FALSE
        )

        counter <- counter + 1
      }
    }
  }

  bind_rows(results) %>%
    group_by(Latent_Dimension) %>%
    arrange(
      desc(Importance_Mean),
      .by_group = TRUE
    ) %>%
    mutate(
      Rank = row_number()
    ) %>%
    ungroup() %>%
    select(
      Latent_Dimension,
      Rank,
      Emotion,
      AU,
      Importance_Mean,
      Importance_SD,
      Importance_Median,
      Importance_Q2.5,
      Importance_Q97.5,
      Importance_Q25,
      Importance_Q75,
      Dominant_Row,
      Dominant_Loading_Mean,
      Dominant_Loading_Mean_Abs,
      Emotion_Index,
      AU_Index
    )
}


#======================================================================
# 9. Calculate rankings
#======================================================================

B_importance_all <- calculate_B_importance(
  B_draws = B_draws,
  important_dims = important_dims,
  AU_names = AU_names,
  Emotion_names = Emotion_names
)

print(
  B_importance_all,
  n = 30
)


#======================================================================
# 10. Select the top AU-emotion combinations per dimension
#======================================================================

top_n_per_dimension <- 5

B_importance_top <- B_importance_all %>%
  filter(
    Rank <= top_n_per_dimension
  ) %>%
  arrange(
    Latent_Dimension,
    Rank
  )

print(
  B_importance_top,
  n = Inf
)


#======================================================================
# 11. Create formatted credible interval field
#======================================================================

B_importance_top_table <- B_importance_top %>%
  mutate(
    Importance = sprintf(
      "%.3f",
      Importance_Mean
    ),

    SD = sprintf(
      "%.3f",
      Importance_SD
    ),

    CrI_95 = sprintf(
      "%.3f [%.3f, %.3f]",
      Importance_Mean,
      Importance_Q2.5,
      Importance_Q97.5
    ),

    Dominant_Loading = sprintf(
      "%.3f",
      Dominant_Loading_Mean
    )
  ) %>%
  select(
    Latent_Dimension,
    Rank,
    Emotion,
    AU,
    Importance,
    SD,
    CrI_95,
    Dominant_Row,
    Dominant_Loading
  )

print(
  B_importance_top_table,
  n = Inf
)


#======================================================================
# 12. Save complete and top-ranked tables
#======================================================================

write.csv(
  B_importance_all,
  file.path(
    out_dir,
    "B_Importance_All_Emotion_AU_Pairs_D3_D6_D7_D8.csv"
  ),
  row.names = FALSE
)

write.csv(
  B_importance_top,
  file.path(
    out_dir,
    "B_Importance_Top5_Emotion_AU_Pairs_D3_D6_D7_D8.csv"
  ),
  row.names = FALSE
)

write.csv(
  B_importance_top_table,
  file.path(
    out_dir,
    "B_Importance_Top5_Formatted_D3_D6_D7_D8.csv"
  ),
  row.names = FALSE
)






#======================================================================
# 13. Heatmap using all 68 emotion-AU combinations
#======================================================================

heatmap_data <- B_importance_all %>%
  mutate(
    Emotion = factor(
      Emotion,
      levels = Emotion_names
    ),

    AU = factor(
      AU,
      levels = rev(AU_names)
    ),

    Latent_Dimension = factor(
      Latent_Dimension,
      levels = important_dims
    )
  )

p_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = Emotion,
    y = AU,
    fill = Importance_Mean
  )
) +
  geom_tile() +
  facet_wrap(
    ~ Latent_Dimension,
    nrow = 1,
    labeller = labeller(
      Latent_Dimension = function(x) {
        paste0("Dimension ", x)
      }
    )
  ) +
  labs(
    x = "Emotion",
    y = "Action unit",
    fill = "Posterior mean\nimportance",
    title = paste(
      "Emotion--AU loading importance",
      "for latent dimensions 3, 6, 7, and 8"
    )
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(p_heatmap)

ggsave(
  filename = file.path(
    out_dir,
    "B_Importance_Heatmap_D3_D6_D7_D8.pdf"
  ),
  plot = p_heatmap,
  width = 13,
  height = 7
)

ggsave(
  filename = file.path(
    out_dir,
    "B_Importance_Heatmap_D3_D6_D7_D8.png"
  ),
  plot = p_heatmap,
  width = 13,
  height = 7,
  dpi = 300
)


#======================================================================
# 16. Optional: posterior summaries for each row of the B columns
#======================================================================
#
# This provides more detailed information after the squared norm has
# identified an important emotion-AU pair. It shows which row r of
# B_jk[,d] is most responsible for the importance score.
#======================================================================

calculate_B_component_summary <- function(
    B_draws,
    important_dims,
    AU_names,
    Emotion_names
) {

  S <- dim(B_draws)[1]
  J <- dim(B_draws)[2]
  K <- dim(B_draws)[3]
  D <- dim(B_draws)[4]

  output <- vector(
    mode = "list",
    length = length(important_dims) * J * K * D
  )

  counter <- 1

  for (d in important_dims) {

    for (j in seq_len(J)) {

      for (k in seq_len(K)) {

        for (r in seq_len(D)) {

          draws <- B_draws[
            ,
            j,
            k,
            r,
            d
          ]

          output[[counter]] <- data.frame(
            Latent_Dimension = d,
            Emotion = Emotion_names[j],
            AU = AU_names[k],
            Matrix_Row = r,
            Mean = mean(
              draws,
              na.rm = TRUE
            ),
            SD = sd(
              draws,
              na.rm = TRUE
            ),
            Q2.5 = as.numeric(
              quantile(
                draws,
                0.025,
                na.rm = TRUE
              )
            ),
            Q97.5 = as.numeric(
              quantile(
                draws,
                0.975,
                na.rm = TRUE
              )
            ),
            Posterior_Mean_Squared = mean(
              draws^2,
              na.rm = TRUE
            ),
            Pr_Positive = mean(
              draws > 0,
              na.rm = TRUE
            ),
            stringsAsFactors = FALSE
          )

          counter <- counter + 1
        }
      }
    }
  }

  bind_rows(output)
}

B_component_summary <- calculate_B_component_summary(
  B_draws = B_draws,
  important_dims = important_dims,
  AU_names = AU_names,
  Emotion_names = Emotion_names
)

write.csv(
  B_component_summary,
  file.path(
    out_dir,
    "B_Component_Summaries_D3_D6_D7_D8.csv"
  ),
  row.names = FALSE
)


#======================================================================
# 17. Keep component results only for the top-ranked combinations
#======================================================================

top_pairs_key <- B_importance_top %>%
  select(
    Latent_Dimension,
    Emotion,
    AU,
    Rank
  )

B_component_top <- B_component_summary %>%
  inner_join(
    top_pairs_key,
    by = c(
      "Latent_Dimension",
      "Emotion",
      "AU"
    )
  ) %>%
  arrange(
    Latent_Dimension,
    Rank,
    desc(Posterior_Mean_Squared)
  )

write.csv(
  B_component_top,
  file.path(
    out_dir,
    "B_Component_Summaries_Top5_Pairs_D3_D6_D7_D8.csv"
  ),
  row.names = FALSE
)


#======================================================================
# 18. Save all R objects
#======================================================================

save(
  B_importance_all,
  B_importance_top,
  B_importance_top_table,
  B_component_summary,
  B_component_top,
  p_top,
  p_heatmap,
  file = file.path(
    out_dir,
    "D8_Latent_Dimension_Interpretation_Results.RData"
  )
)



