# Run from the repository root.
source("R/packages.R")
source("R/data_checks.R")
check_packages()
required_inputs <- c("stan/STAN_Paper2_theta_Identity.stan",
                     "data/private/Data_all.RData",
                     "data/private/imputed_matrix.csv")
for (p in required_inputs) cat(if (file.exists(p)) "FOUND " else "MISSING ", p, "\n", sep="")
cat("R version:", R.version.string, "\n")
