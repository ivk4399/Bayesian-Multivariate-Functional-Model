# Minimal package checks; do not auto-install during reproducibility runs.
required_packages <- c("rstan", "pROC", "splines", "dplyr", "tidyr",
                       "ggplot2", "readxl", "data.table", "lme4")
check_packages <- function(pkgs = required_packages) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))
  invisible(TRUE)
}
