

# ============================================================
# Data Validation: Facial Action Unit (AU) Trajectories
# Bayesian Multivariate Functional Model
# ============================================================

# Expected data structure:
# Rows    = time points
# Columns = AU-emotion-subject combinations
#
# Example column name: AU01_Angry S1

validate_au_matrix <- function(x, name = "AU matrix") {

  # 1. Check input type
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop(name, " must be a matrix or data frame.")
  }

  x <- as.matrix(x)

  # 2. Check numeric values
  if (!is.numeric(x)) {
    stop(name, " must contain numeric values.")
  }

  # 3. Check dimensions
  if (nrow(x) == 0 || ncol(x) == 0) {
    stop(name, " must not be empty.")
  }

  # 4. Check column names
  if (is.null(colnames(x)) ||
      anyNA(colnames(x)) ||
      any(!nzchar(colnames(x)))) {
    stop(name, " must have valid column names.")
  }

  if (anyDuplicated(colnames(x))) {
    stop(name, " contains duplicate column names.")
  }

  # 5. Define the 17 Action Units used in the study
  valid_aus <- c(
    "AU01", "AU02", "AU04", "AU05",
    "AU06", "AU07", "AU09", "AU10",
    "AU12", "AU14", "AU15", "AU17",
    "AU20", "AU23", "AU25", "AU26",
    "AU45"
  )

  # 6. Define the four emotions
  valid_emotions <- c(
    "Angry", "Happy", "Sad", "Surprised"
  )

  # 7. Construct expected column-name pattern
  pattern <- paste0(
    "^(",
    paste(valid_aus, collapse = "|"),
    ")_(",
    paste(valid_emotions, collapse = "|"),
    ") S[0-9]+$"
  )

  # 8. Validate column names
  invalid_names <- colnames(x)[
    !grepl(pattern, colnames(x))
  ]

  if (length(invalid_names) > 0) {
    stop(
      name,
      " contains invalid column names: ",
      paste(invalid_names, collapse = ", "),
      "\nExpected format: AU##_Emotion S#."
    )
  }

  # 9. Check missing or nonfinite values
  if (any(!is.finite(x))) {
    stop(
      name,
      " contains NA, NaN, or Inf values."
    )
  }

  # 10. Return success invisibly
  invisible(TRUE)
}
