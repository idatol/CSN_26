
source("01_functions.R")
nets <- readRDS("../results/networks.rds")

gamma <- 0.2
p0 <- 0.1
tmax <- 1000
R <- 20
factor <- c(below = 0.8, above = 1.2)

set.seed(7)
rows <- list()
curves <- list()
for (name in names(nets)) {
  A <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  l1 <- lambda1(nets[[name]])
  for (side in names(factor)) {
    beta <- factor[[side]] * gamma / l1
    runs <- sim_many(A, beta, gamma, p0, tmax, R)
    curves[[paste(name, side)]] <- runs
    last <- runs[(tmax - 99):(tmax + 1), , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
      network = name, side = side, lambda1 = l1, beta = beta, gamma = gamma,
      s = l1 * beta / gamma,
      final_frac = mean(last),  # mean over last 100 steps and runs
      runs_alive = sum(runs[tmax + 1, ] > 0), # runs still infected at tmax
      extinction_time = median(apply(runs, 2, function(f) {
        z <- which(f == 0); if (length(z)) z[1] - 1 else NA }), na.rm = TRUE)
    )
  }
  cat(name, "done\n")
}
summary2 <- do.call(rbind, rows)
print(summary2, digits = 3)
write.csv(summary2, "../results/task2_summary.csv", row.names = FALSE)
saveRDS(curves, "../results/task2_curves.rds")

png("../results/task2_below_above.png", width = 1800, height = 1150, res = 200)
par(mfrow = c(2, 3), mar = c(4, 4, 2.2, 0.5), mgp = c(2.3, 0.7, 0))
for (name in names(nets)) {
  b <- curves[[paste(name, "below")]]; a <- curves[[paste(name, "above")]]
  ymax <- max(0.15, quantile(a, 0.99))
  plot(NA, xlim = c(0, tmax), ylim = c(0, ymax),
       xlab = "time step t", ylab = "fraction infected",
       main = bquote(.(name) * ":" ~ 1/lambda[1] == .(sprintf("%.4f", 1 / lambda1(nets[[name]])))))
  for (r in 1:R) {
    lines(0:tmax, b[, r], col = adjustcolor("#003049", 0.15))
    lines(0:tmax, a[, r], col = adjustcolor("#c1121f", 0.15))
  }
  lines(0:tmax, rowMeans(b), col = "#003049", lwd = 2)
  lines(0:tmax, rowMeans(a), col = "#c1121f", lwd = 2)
  legend("topright", bty = "n", lwd = 2, col = c("#c1121f", "#003049"),
         legend = c("s = 1.2", "s = 0.8"))
}
dev.off()
