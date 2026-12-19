
source("01_functions.R")
dir.create("../results", showWarnings = FALSE)

nets <- build_networks()
saveRDS(nets, "../results/networks.rds")
desc <- describe_networks(nets)

# fixed parameters for every network
beta <- 0.02
gamma <- 0.2
p0 <- 0.05
tmax <- 200
R <- 20

desc$threshold  <- 1 / desc$lambda1
desc$s          <- desc$lambda1 * beta / gamma
desc$prediction <- ifelse(desc$s > 1, "epidemic", "dies out")

set.seed(42)
curves <- list()
for (name in names(nets)) {
  A <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  runs <- sim_many(A, beta, gamma, p0, tmax, R)
  curves[[name]] <- runs
  desc$final_frac[desc$network == name] <- mean(runs[(tmax - 49):(tmax + 1), ])
  cat(name, "done\n")
}
desc$beta <- beta; desc$gamma <- gamma; desc$p0 <- p0
print(desc, digits = 3)
write.csv(desc, "../results/task1_summary.csv", row.names = FALSE)
saveRDS(curves, "../results/task1_curves.rds")

png("../results/task1_infected_over_time.png",
    width = 1800, height = 1200, res = 200)
par(mar = c(4.5, 4.5, 2, 1))
plot(NA, xlim = c(0, tmax), ylim = c(0, 1), xlab = "time step t",
     ylab = "fraction infected",
     main = sprintf("beta = %.2f, gamma = %.2f, p0 = %.2f (mean of %d runs)",
     beta, gamma, p0, R))

for (name in names(curves)) {
  q <- apply(curves[[name]], 1, quantile, c(0.1, 0.9))
  polygon(c(0:tmax, tmax:0), c(q[1, ], rev(q[2, ])),
          col = adjustcolor(net_cols[name], 0.2), border = NA)
  lines(0:tmax, rowMeans(curves[[name]]), col = net_cols[name], lwd = 2)
}
legend(x = 110, y = 0.8, bty = "n", lwd = 2, col = net_cols[names(curves)],
       legend = sprintf("%s (lambda1 = %.1f)", names(curves), desc$lambda1))
dev.off()
