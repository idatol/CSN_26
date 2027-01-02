source("01_functions.R")
library(parallel)
nets <- readRDS("../results/networks.rds")
ncores <- max(1, detectCores() - 2)
# makes the parallel runs reproducible
RNGkind("L'Ecuyer-CMRG")
gamma <- 0.2

# NLDS of Chakrabarti et al. deterministic, assumes neighbours independent
# p_i(t) = 1 - zeta_i * (1 - p_i + gamma p_i),  zeta_i = prod_j (1 - beta p_j)^A_ij
# returns mean p over the last 100 steps
nlds <- function(adj_matrix, beta, gamma, p0, tmax = 3000) {
  p <- rep(p0, nrow(adj_matrix))
  total <- 0
  for (step in 1:tmax) {
    zeta <- exp(as.vector(adj_matrix %*% log1p(-beta * p)))
    p <- 1 - zeta * (1 - p + gamma * p)
    if (step > tmax - 100) total <- total + mean(p)
  }
  total / 100
}

# summary of a (tmax+1) x n_runs matrix of runs
summarise_runs <- function(runs, tmax) {
  alive_end <- runs[tmax + 1, ] > 0
  last <- runs[(tmax - 99):(tmax + 1), , drop = FALSE]
  data.frame(alive_1000 = mean(runs[1001, ] > 0),
             alive_5000 = mean(alive_end),
             final_frac = mean(last), # dead runs count as zero
             final_frac_alive = if (any(alive_end))
             mean(last[, alive_end]) else 0) # only runs still alive
}

# fine sweep around the threshold
s_fine <- c(0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.5, 4)
p0 <- 0.1
tmax <- 5000
n_runs <- 40

set.seed(2026)
fine <- list()

for (name in names(nets)) {
  adj_matrix <- as_adjacency_matrix(nets[[name]], sparse = TRUE)
  lambda1_value <- lambda1(nets[[name]])
  sweep_results <- mclapply(s_fine, function(s) {
    beta <- s * gamma / lambda1_value
    runs <- sim_many(adj_matrix, beta, gamma, p0, tmax, n_runs)
    cbind(data.frame(network = name, s = s, beta = beta), summarise_runs(runs, tmax), nlds = nlds(adj_matrix, beta, gamma, p0))
  }, mc.cores = ncores, mc.set.seed = TRUE)
  fine[[name]] <- do.call(rbind, sweep_results)
  cat(name, "done\n")
}
fine <- do.call(rbind, fine)

# empirical threshold
first_s <- function(net_data, col) net_data$s[which(net_data[[col]] >= 0.5)[1]]
emp <- do.call(rbind, lapply(names(nets), function(name) {
  net_data <- fine[fine$network == name, ]; net_data <- net_data[order(net_data$s), ]
  data.frame(network = name, lambda1 = lambda1(nets[[name]]),
             s_star_1000 = first_s(net_data, "alive_1000"),
             s_star_5000 = first_s(net_data, "alive_5000"))
}))
emp$beta_gamma_5000 <- emp$s_star_5000 / emp$lambda1
print(emp, digits = 3, row.names = FALSE)
write.csv(fine, "../results/fine_sweep.csv", row.names = FALSE)
write.csv(emp, "../results/empirical_threshold.csv", row.names = FALSE)

# finite size, BA and star with more nodes
sizes <- c(1000, 4000, 16000)
s_size <- c(1, 1.2, 1.4, 1.6, 1.8, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.5, 4)
set.seed(99)
size_rows <- list()

for (model in c("BA", "Star")) for (n in sizes) {
  g <- if (model == "BA") sample_pa(n, m = 3, directed = FALSE)
  else make_star(n, mode = "undirected")

  adj_matrix <- as_adjacency_matrix(g, sparse = TRUE)
  lambda1_value <- lambda1(g)
  sweep_results <- mclapply(s_size, function(s) {
    runs <- sim_many(adj_matrix, s * gamma / lambda1_value, gamma, p0, tmax, n_runs)
    cbind(data.frame(model = model, n = n, lambda1 = lambda1_value, s = s), summarise_runs(runs, tmax))
  }, mc.cores = ncores, mc.set.seed = TRUE)

  size_rows[[length(size_rows) + 1]] <- do.call(rbind, sweep_results)
  cat(model, n, "done\n")
}
size_df <- do.call(rbind, size_rows)
write.csv(size_df, "../results/size_sweep.csv", row.names = FALSE)
print(reshape(size_df[, c("model", "n", "s", "alive_5000")], idvar = c("model", "s"), timevar = "n", direction = "wide"), row.names = FALSE)

# decay rate below the threshold from task 2 runs with s = 0.8
task2_curves <- readRDS("../results/task2_curves.rds")
decay <- do.call(rbind, lapply(names(nets), function(name) {
  mean_curve <- rowMeans(task2_curves[[paste(name, "below")]])
  steps <- seq_along(mean_curve) - 1
  idx <- which(steps >= 5 & mean_curve > 0.002)

  data.frame(network = name, predicted = log(1 - gamma * (1 - 0.8)), fitted = unname(coef(lm(log(mean_curve[idx]) ~ steps[idx]))[2]))
}))

print(decay, digits = 3, row.names = FALSE)
write.csv(decay, "../results/decay_rates.csv", row.names = FALSE)

# figures
xlab_s <- expression(s == lambda[1] * beta / gamma)

png("../results/task2_decay_log.png", width = 1500, height = 1000, res = 200)
par(mar = c(4.2, 4.5, 1, 1))
plot(NA, xlim = c(0, 120), ylim = c(1e-3, 0.1), log = "y", xlab = "time step t", ylab = "mean fraction infected (log scale)")

for (name in names(nets)) {
  mean_curve <- rowMeans(task2_curves[[paste(name, "below")]])[1:121]
  mean_curve[mean_curve == 0] <- NA
  lines(0:120, mean_curve, col = net_cols[name], lwd = 2)
}

lines(0:120, 0.1 * (1 - gamma * 0.2)^(0:120), lty = 2, lwd = 2)
legend("bottomleft", bty = "n", lwd = 2, lty = c(rep(1, 6), 2), col = c(net_cols[names(nets)], "black"), legend = c(names(nets), expression(linear ~ model ~ 0.1 %.% 0.96^t)))
dev.off()

# simulation vs NLDS endemic level
png("../results/sim_vs_nlds.png", width = 1800, height = 1150, res = 200)
par(mfrow = c(2, 3), mar = c(4, 4, 2.2, 0.5), mgp = c(2.3, 0.7, 0))

for (name in names(nets)) {
  net_data <- fine[fine$network == name, ]
  plot(net_data$s, net_data$nlds, type = "l", lwd = 2, lty = 2, ylim = c(0, 0.8), xlab = xlab_s, ylab = "fraction infected", main = name)
  lines(net_data$s, net_data$final_frac, type = "o", pch = 19, cex = 0.7, lwd = 2, col = net_cols[name])
  abline(v = 1, lty = 3, col = "grey40")
  legend("topleft", bty = "n", lwd = 2, lty = c(2, 1), col = c("black", net_cols[name]), legend = c("NLDS", "simulation"))
}
dev.off()

# survival probability
# t = 1000 vs t = 5000, and network size
png("../results/survival_fine.png", width = 2000, height = 850, res = 200)
par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2, 1))
plot(NA, xlim = range(s_fine), ylim = c(0, 1), xlab = xlab_s, ylab = "fraction of runs still infected", main = "n = 1000")
abline(v = 1, lty = 2, col = "grey40")

for (name in names(nets)) {
  net_data <- fine[fine$network == name, ]
  lines(net_data$s, net_data$alive_1000, type = "o", pch = 1, cex = 0.6, lwd = 1, lty = 3, col = net_cols[name])
  lines(net_data$s, net_data$alive_5000, type = "o", pch = 19, cex = 0.7, lwd = 2, col = net_cols[name])
}

legend("bottomright", bty = "n", lwd = c(rep(2, 6), 1, 2), lty = c(rep(1, 6), 3, 1), pch = c(rep(NA, 6), 1, 19),
       col = c(net_cols[names(nets)], "grey30", "grey30"), legend = c(names(nets), "t = 1000", "t = 5000"), cex = 0.85)

plot(NA, xlim = range(s_size), ylim = c(0, 1), xlab = xlab_s, ylab = "fraction of runs still infected at t = 5000", main = "BA and star, different sizes")
abline(v = 1, lty = 2, col = "grey40")
pchs <- c(`1000` = 1, `4000` = 17, `16000` = 19)
ltys <- c(`1000` = 3, `4000` = 2, `16000` = 1)

for (model in c("BA", "Star")) for (n in sizes) {
  net_data <- size_df[size_df$model == model & size_df$n == n, ]
  lines(net_data$s, net_data$alive_5000, type = "o", pch = pchs[as.character(n)], cex = 0.7, lwd = 2, lty = ltys[as.character(n)], col = net_cols[model])
}

legend("bottomright", bty = "n", lwd = 2, cex = 0.85, col = rep(net_cols[c("BA", "Star")], each = 3),
       lty = rep(ltys, 2), pch = rep(pchs, 2), legend = paste(rep(c("BA", "Star"), each = 3), "n =", rep(sizes, 2)))
dev.off()

# Back to the default for the other scripts
RNGkind("Mersenne-Twister")
