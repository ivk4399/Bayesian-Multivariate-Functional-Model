# SYNTHETIC FORMAT EXAMPLE ONLY. Not study data and not suitable for results.
set.seed(20261103)
subjects <- 1:4
au <- c("AU01", "AU02")
emotions <- c("Angry", "Happy", "Sad", "Surprised")
cols <- unlist(lapply(subjects, function(s)
  unlist(lapply(emotions, function(e) paste0(au, "_", e, " S", s)))))
Y_example <- matrix(runif(20 * length(cols), 0, 5), nrow=20,
                    dimnames=list(NULL, cols))

saveRDS(Y_example, "data/example/synthetic_AU_curves.rds")
write.csv(data.frame(subject=subjects, ASD=c(0,0,1,1)),
          "data/example/synthetic_subject_labels.csv", row.names=FALSE)
