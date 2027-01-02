
source("01_functions.R")
nets <- readRDS("../results/networks.rds")

gamma <- 0.2
p0 <- 0.1
tmax <- 1000
n_runs <- 20
s_values <- c(below = 0.8, above = 1.2)

set.seed(7)
rows <- list()
curves <- list()

for (name in names(nets)) {
  adj_matrix <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  lambda1_value <- lambda1(nets[[name]])

  for (side in names(s_values)) {
    beta <- s_values[[side]] * gamma / lambda1_value
    runs <- sim_many(adj_matrix, beta, gamma, p0, tmax, n_runs)
    curves[[paste(name, side)]] <- runs
    last <- runs[(tmax - 99):(tmax + 1), , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
      network = name, side = side, lambda1 = lambda1_value, beta = beta, gamma = gamma,
      s = lambda1_value * beta / gamma,
      final_frac = mean(last), # mean over last 100 steps and runs
      runs_alive = sum(runs[tmax + 1, ] > 0), # runs still infected at tmax
      extinction_time = median(apply(runs, 2, function(run) { zero_steps <- which(run == 0); if (length(zero_steps)) zero_steps[1] - 1 else NA }), na.rm = TRUE)
    )
  }
  cat(name, "done\n")
}

# combine rows into a single data frame and save results
summary2 <- do.call(rbind, rows)
print(summary2, digits = 3)
write.csv(summary2, "../results/task2_summary.csv", row.names = FALSE)
saveRDS(curves, "../results/task2_curves.rds")
png("../results/task2_below_above.png", width = 1800, height = 1150, res = 200)
par(mfrow = c(2, 3), mar = c(4, 4, 2.2, 0.5), mgp = c(2.3, 0.7, 0))

for (name in names(nets)) {
  runs_below <- curves[[paste(name, "below")]]
  runs_above <- curves[[paste(name, "above")]]
  ymax <- max(0.15, quantile(runs_above, 0.99))
  plot(NA, xlim = c(0, tmax), ylim = c(0, ymax),
       xlab = "time step t", ylab = "fraction infected",
       main = bquote(.(name) * ":" ~ 1/lambda[1] == .(sprintf("%.4f", 1 / lambda1(nets[[name]])))))

  for (run in 1:n_runs) {
    lines(0:tmax, runs_below[, run], col = adjustcolor("#003049", 0.15))
    lines(0:tmax, runs_above[, run], col = adjustcolor("#c1121f", 0.15))
  }

  lines(0:tmax, rowMeans(runs_below), col = "#003049", lwd = 2)
  lines(0:tmax, rowMeans(runs_above), col = "#c1121f", lwd = 2)
  legend("topright", bty = "n", lwd = 2, col = c("#c1121f", "#003049"), legend = c("s = 1.2", "s = 0.8"))
}
dev.off()
