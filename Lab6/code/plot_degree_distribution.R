# Reused from Lab 2 (plot_degree_distribution.R).
# Plots the empirical degree distribution at t_max of every BA variant (no models).
# Run from the code/ folder.
library(ggplot2)

dir.create("../figures", showWarnings = FALSE)
variants <- read.table("../list.txt", header = TRUE, as.is = c("model", "file"))

for (l in 1:nrow(variants)) {
  variant <- variants$model[l]
  print(variant)

  degree_sequence <- read.table(file.path("..", variants$file[l]), header = FALSE)
  k <- degree_sequence$V1
  k <- k[k > 0]   # log scale cannot show degree 0
  N <- length(k)
  p <- table(k) / N

  df <- data.frame(k = as.numeric(names(p)), p = as.numeric(p))

  #Normal plot
  plot_normal <- ggplot(df, aes(x = k, y = p)) +
    geom_point() +
    labs(x = "Degree k", y = "p(k)", title = variant)
  ggsave(file.path("..", "figures", paste0(variant, "_normal.pdf")), plot_normal, width = 6, height = 4)

  #Log-log plot
  plot_loglog <- plot_normal + scale_x_log10() + scale_y_log10() +
    labs(x = "Degree k (log scale)", y = "p(k) (log scale)", title = paste0(variant, " (log-log)"))
  ggsave(file.path("..", "figures", paste0(variant, "_loglog.pdf")), plot_loglog, width = 6, height = 4)
}
