
source("01_functions.R")
dir.create("../results", showWarnings = FALSE)

nets <- build_networks()
saveRDS(nets, "../results/networks.rds")
desc <- describe_networks(nets)

# fixed parameters for every network
beta <- 0.02
gamma <- 0.2
p0 <- 0.05
tmax <- 3000
n_runs <- 20

desc$threshold <- 1 / desc$lambda1
desc$s <- desc$lambda1 * beta / gamma
desc$prediction <- ifelse(desc$s > 1, "epidemic", "dies out")

set.seed(42)
curves <- list()

for (name in names(nets)) {
  adj_matrix <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  runs <- sim_many(adj_matrix, beta, gamma, p0, tmax, n_runs)
  curves[[name]] <- runs
  desc$final_frac[desc$network == name] <- mean(runs[(tmax - 99):(tmax + 1), ])
  desc$alive_200[desc$network == name] <- sum(runs[201, ] > 0)
  desc$alive_1000[desc$network == name] <- sum(runs[1001, ] > 0)
  desc$alive_end[desc$network == name] <- sum(runs[tmax + 1, ] > 0)
  desc$extinction_median[desc$network == name] <- median(apply(runs, 2, function(run) {
    zero_steps <- which(run == 0); if (length(zero_steps)) zero_steps[1] - 1 else NA }), na.rm = TRUE)
  cat(name, "done\n")
}

desc$beta <- beta
desc$gamma <- gamma
desc$p0 <- p0

print(desc, digits = 3)
write.csv(desc, "../results/task1_summary.csv", row.names = FALSE)
saveRDS(curves, "../results/task1_curves.rds")

# left: linear scale without the complete graph (it sits at 1 the whole time)
# right: log scale over the first 80 steps, all networks
png("../results/task1_infected.png", width = 2000, height = 850, res = 200)
par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2, 1), cex.lab = 1.1)
small <- setdiff(names(curves), "Complete")
plot(NA, xlim = c(0, tmax), ylim = c(0, 0.12), xlab = "time step t", ylab = "fraction infected", main = "without the complete graph")

for (name in small) {
  quantile_band <- apply(curves[[name]], 1, quantile, c(0.1, 0.9))
  polygon(c(0:tmax, tmax:0), c(quantile_band[1, ], rev(quantile_band[2, ])), col = adjustcolor(net_cols[name], 0.2), border = NA)
  lines(0:tmax, rowMeans(curves[[name]]), col = net_cols[name], lwd = 2)
}

legend("right", bty = "n", lwd = 2, col = net_cols[small], legend = small)
plot(NA, xlim = c(0, 80), ylim = c(1e-3, 1), log = "y", xlab = "time step t", ylab = "fraction infected (log scale)", main = "first 80 steps, all networks")

for (name in names(curves)) {
  mean_curve <- rowMeans(curves[[name]])[1:81]
  mean_curve[mean_curve == 0] <- NA
  lines(0:80, mean_curve, col = net_cols[name], lwd = 2)
}

legend("top", inset = c(0, 0.07), ncol = 2, cex = 0.8, bty = "n", lwd = 2, col = net_cols[names(curves)], legend = sapply(seq_along(curves), function(i)
      as.expression(bquote(.(names(curves)[i]) ~ (lambda[1] == .(sprintf("%.1f", desc$lambda1[i])))))))
dev.off()
