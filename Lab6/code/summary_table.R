# Reused from Lab 2 (summary_table.R): basic statistics of the degree sequence at
# t_max of every BA variant, saved to results/table1.csv. Run from the code/ folder.
summarise_variant <- function(variant, file) {
  k <- read.table(file, header = FALSE)$V1
  k <- k[k > 0]                              # same filtering as parameter_estimation.R
  N <- length(k)                             # number of nodes
  M <- sum(k)                                # sum of degrees
  data.frame(Model = variant, N = N, MaxDegree = max(k),
             MeanDegree = M / N, InvMeanDegree = N / M)
}

dir.create("../results", showWarnings = FALSE)
variants <- read.table("../list.txt", header = TRUE, as.is = c("model", "file"))

table1 <- data.frame()
for (x in 1:nrow(variants)) {
  table1 <- rbind(table1, summarise_variant(variants$model[x], file.path("..", variants$file[x])))
}

print(table1, digits = 4)
write.csv(table1, "../results/table1.csv", row.names = FALSE)
