
source("01_functions.R")
nets <- readRDS("../results/networks.rds")

gamma <- 0.2
p0 <- 0.1
tmax <- 500
R <- 10
s_grid <- c(0.5, 0.8, 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8)

set.seed(11)
rows <- list()
for (name in names(nets)) {
  A <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  l1 <- lambda1(nets[[name]])
  for (s in s_grid) {
    beta <- s * gamma / l1
    if (beta > 1) next
    runs <- sim_many(A, beta, gamma, p0, tmax, R)
    rows[[length(rows) + 1]] <- data.frame(
      network = name, s = s, beta = beta,
      final_frac = mean(runs[(tmax - 99):(tmax + 1), ]),
      survival = mean(runs[tmax + 1, ] > 0))
  }
  cat(name, "done\n")
}
sweep <- do.call(rbind, rows)
write.csv(sweep, "../results/sweep_summary.csv", row.names = FALSE)
print(reshape(sweep[, c("network", "s", "survival")],
              idvar = "s", timevar = "network",
              direction = "wide"), row.names = FALSE)

png("../results/sweep_threshold.png", width = 2400, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
for (what in c("final_frac", "survival")) {
  plot(NA, xlim = range(s_grid), ylim = c(0, 1), log = "x",
       xlab = expression(s == lambda[1] * beta / gamma),
       ylab = if (what == "final_frac") "fraction infected (last 100 steps)"
       else "fraction of runs alive at t = 500")
  abline(v = 1, lty = 2, col = "#000000")
  for (name in names(nets)) {
    d <- sweep[sweep$network == name, ]
    lines(d$s, d[[what]], col = net_cols[name],
          lwd = 2, type = "b", pch = 19, cex = 0.7)
  }
  if (what == "final_frac")
    legend("topleft", bty = "n", lwd = 2, col = net_cols[names(nets)],
           legend = names(nets))
}
dev.off()
