
# ============================================================
# Synthetic Example Dataset
# Bayesian Multivariate Functional Model
# ============================================================
# These are artificial data, not actual study observations.
# Intended for testing data parsing and validation.

set.seed(2026)

AU_names <- c(
  "AU01", "AU02", "AU04", "AU05",
  "AU06", "AU07", "AU09", "AU10",
  "AU12", "AU14", "AU15", "AU17",
  "AU20", "AU23", "AU25", "AU26",
  "AU45"
)

Emotion_names <- c(
  "Angry", "Happy", "Sad", "Surprised"
)

# Small example: 3 NT subjects and 2 ASD subjects
n_NT <- 3
n_ASD <- 2
n_time <- 50

generate_group <- function(n_subjects) {

  combinations <- expand.grid(
    AU = AU_names,
    Emotion = Emotion_names,
    Subject = seq_len(n_subjects),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  column_names <- paste0(
    combinations$AU, "_",
    combinations$Emotion, " S",
    combinations$Subject
  )

  time <- seq(0, 1, length.out = n_time)

  Y <- vapply(
    seq_len(nrow(combinations)),
    function(i) {
      baseline <- runif(1, 0.5, 1.5)
      amplitude <- runif(1, 0.2, 1.0)

      pmax(
        0,
        pmin(
          5,
          baseline +
            amplitude * sin(2 * pi * time) +
            rnorm(n_time, 0, 0.15)
        )
      )
    },
    numeric(n_time)
  )

  colnames(Y) <- column_names

  Y
}

Y_tr_ASD0 <- generate_group(n_NT)
Y_tr_ASD  <- generate_group(n_ASD)

# Save synthetic data only
save(
  Y_tr_ASD0,
  Y_tr_ASD,
  file = "data/example/synthetic_AU_data.RData"
)

cat("Synthetic AU dataset generated successfully.\n")
cat("NT matrix:", dim(Y_tr_ASD0), "\n")
cat("ASD matrix:", dim(Y_tr_ASD), "\n")
