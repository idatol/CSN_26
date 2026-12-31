# figures of the report, drawn from the saved results (no new simulations
# except the graph statistics printed at the end)
source("01_functions.R")
nets <- readRDS("../results/networks.rds")
cols <- replace(net_cols, "Star", "#c79a00")   # darker yellow, readable in print
pchs <- c(ER = 16, BA = 17, WS = 15, Complete = 18, Tree = 4, Star = 8)

# Task 1: linear axis (all networks) and logarithmic y axis (decay)
c1 <- readRDS("../results/task1_curves.rds")
pdf("../results/fig_task1.pdf", width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1.5, 0.8))
for (lg in c("", "y")) {
  plot(NA, xlim = c(0, 200), ylim = if (lg == "") c(0, 1) else c(5e-5, 1), log = lg,
       xlab = "time step t", ylab = "fraction infected", yaxt = if (lg == "") "s" else "n",
       main = if (lg == "") "linear scale" else "logarithmic y axis", font.main = 1)
  if (lg == "y") axis(2, 10^(-4:0), c("0.0001", "0.001", "0.01", "0.1", "1"))
  for (nm in names(c1)) {
    if (lg == "") {
      q <- apply(c1[[nm]], 1, quantile, c(0.1, 0.9))
      polygon(c(0:200, 200:0), c(q[1, ], rev(q[2, ])),
              col = adjustcolor(cols[nm], 0.2), border = NA)
    }
    m <- rowMeans(c1[[nm]])
    lines((0:200)[m > 0], m[m > 0], col = cols[nm], lwd = 2)
  }
  if (lg == "") legend("right", bty = "n", lwd = 2, col = cols[names(c1)],
                       legend = names(c1), inset = c(0.02, 0))
}
dev.off()

# Task 2 below the threshold: mean of 20 runs against the bound p0 (1-gamma(1-s))^t
c2 <- readRDS("../results/task2_curves.rds")
pdf("../results/fig_decay.pdf", width = 6, height = 4)
par(mar = c(4.2, 4.2, 0.8, 0.8))
plot(NA, xlim = c(0, 200), ylim = c(5e-5, 0.12), log = "y", yaxt = "n",
     xlab = "time step t", ylab = "fraction infected (mean of 20 runs)")
axis(2, 10^(-4:-1), c("0.0001", "0.001", "0.01", "0.1"))
bound <- 0.1 * 0.96^(0:1000)
for (nm in names(nets)) {
  m <- rowMeans(c2[[paste(nm, "below")]])
  lines((0:1000)[m > 0], m[m > 0], col = cols[nm], lwd = 2)
  k <- 1:101
  cat(nm, "max mean/bound for t <= 100:", max(m[k] / bound[k]),
      " last extinction:", max(which(m > 0)), "\n")
}
lines(0:1000, bound, lty = 2, lwd = 2)
legend("topright", bty = "n", lwd = 2, lty = c(rep(1, 6), 2), col = c(cols[names(nets)], "black"),
       legend = c(names(nets), "theoretical bound"))
dev.off()

# sweep: simulation (points) against the deterministic theory (dashed)
d <- read.csv("../results/checks_theory.csv")
pdf("../results/fig_sweep.pdf", width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.4, 4.2, 0.8, 0.8))
for (w in c("final_frac", "survival")) {
  plot(NA, xlim = c(0.5, 8), ylim = c(0, 1), log = "x",
       xlab = expression(s == lambda[1] * beta / gamma),
       ylab = if (w == "final_frac") "fraction infected (last 100 steps)" else
         "fraction of runs alive at t = 500")
  abline(v = 1, lty = 3)
  for (nm in names(nets)) {
    e <- d[d$network == nm, ]
    lines(e$s, e[[w]], type = "o", col = cols[nm], pch = pchs[nm], lwd = 1.5)
    if (w == "final_frac") { u <- e[e$s > 1, ]
      lines(c(1, u$s), c(0, u$theory), col = cols[nm], lty = 2) }
  }
  if (w == "final_frac") legend("topleft", bty = "n", col = cols[names(nets)],
                                pch = pchs[names(nets)], lwd = 1.5, legend = names(nets), cex = 0.9)
}
dev.off()
cat("transitivity:\n"); print(sapply(nets, transitivity))
cat("giant component ER:", max(components(nets$ER)$csize), "\n")
cat("isolated etc:", sort(components(nets$ER)$csize), "\n")
