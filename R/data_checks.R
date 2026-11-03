# Dataset schema checks for the expected transformed AU matrices.
validate_au_matrix <- function(x, name = "AU matrix") {
  stopifnot(is.matrix(x) || is.data.frame(x))
  x <- as.matrix(x)
  if (!is.numeric(x)) stop(name, " must be numeric")
  if (is.null(colnames(x))) stop(name, " must have curve column names")
  rx <- "^AU[0-9]{2}_(Angry|Happy|Sad|Surprised) S[0-9]+$"
  if (any(!grepl(rx, colnames(x)))) {
    stop(name, " has column names inconsistent with AU##_Emotion S#")
  }
  if (any(!is.finite(x))) stop(name, " contains missing or nonfinite values")
  invisible(TRUE)
}
