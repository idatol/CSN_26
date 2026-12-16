# ============================================
# Lab 6 - Network dynamics
# 07: figures of the report
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
mr <- readRDS("results/main_runs.rds")
rp <- readRDS("results/replicates.rds")
an <- readRDS("results/analysis.rds")
dir.create("results/figures", showWarnings = FALSE)
track <- c(1, 10, 100, 1000)
cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")

# log-spaced indices so the pdf is not huge
lidx <- function(t) unique(round(exp(seq(log(min(t)), log(max(t)), length.out = 1500))))

# ---------- 1. BA: k'(t) ----------
pdf("results/figures/fig1_ba_ts.pdf", width = 7, height = 5)
plot(NA, xlim = c(1, 1e5), ylim = c(0.3, 1500), log = "xy", xlab = "t", ylab = "k'(t)",
     main = "Growth + preferential attachment")
for (j in 1:4) {
  ti <- track[j]; t <- lidx(ti:1e5)
  lines(t, mr$ba$ts[t, j] * sqrt(ti), col = cols[j])
  lines(t, rp$ens_mean$BA[t, j] * sqrt(ti), col = cols[j], lty = 2, lwd = 2)
  lines(t, exact_ba(t, ti, 20) * sqrt(ti), col = cols[j], lty = 3, lwd = 1.5)
}
lines(1:1e5, sqrt(1:1e5), lwd = 2.5)
legend("topleft", bty = "n", cex = 0.8,
       legend = c(paste0("t_i = ", track), "one run (solid)", "mean of 50 runs (dashed)",
                  "exact expectation (dotted)", "Eq. 2: m0 t^(1/2)"),
       col = c(cols, "grey40", "grey40", "grey40", "black"), lty = c(1, 1, 1, 1, 1, 2, 3, 1),
       lwd = c(1, 1, 1, 1, 1, 2, 1.5, 2.5))
dev.off()

# ---------- 2. RA: k''(t) ----------
pdf("results/figures/fig2_ra_ts.pdf", width = 7, height = 5)
plot(NA, xlim = c(1, 1e5), ylim = c(0, 13), log = "x", xlab = "t", ylab = "k''(t)",
     main = "Growth + random attachment")
for (j in 1:4) {
  ti <- track[j]; t <- lidx(ti:1e5)
  lines(t, mr$ra$ts[t, j] + log(5 + ti - 1) - 1, col = cols[j])
  lines(t, rp$ens_mean$RA[t, j] + log(5 + ti - 1) - 1, col = cols[j], lty = 2, lwd = 2)
}
tt <- lidx(1:1e5)
lines(tt, log(1 + tt - 1), lwd = 2.5)
lines(tt, log(5 + tt - 1), lwd = 2.5, lty = 4, col = "grey30")
legend("topleft", bty = "n", cex = 0.8,
       legend = c(paste0("t_i = ", track), "one run (solid)", "mean of 50 runs (dashed)",
                  "Eq. 5 (guide): m0 log(m0 + t - 1)", "slides: m0 log(n0 + t - 1)"),
       col = c(cols, "grey40", "grey40", "black", "grey30"), lty = c(1, 1, 1, 1, 1, 2, 1, 4),
       lwd = c(1, 1, 1, 1, 1, 2, 2.5, 2.5))
dev.off()

# ---------- 3. NG: k(t) ----------
pdf("results/figures/fig3_ng_ts.pdf", width = 7, height = 5)
plot(NA, xlim = c(0, 1e5), ylim = c(0, 260), xlab = "t", ylab = "k(t)",
     main = "No growth + preferential attachment")
rect(0, -10, 1000, 300, col = "grey90", border = NA)
tt <- round(seq(1, 1e5, length.out = 2000))
for (j in 1:4) {
  lines(tt, mr$ng$ts[tt, j], col = cols[j])
  lines(tt, rp$ens_mean$NG[tt, j], col = cols[j], lty = 2, lwd = 2)
}
lines(tt, 2 * tt / 1000, lwd = 2.5)
lines(tt, exact_ng(tt, 1000, 1, 2000), lwd = 2, lty = 3, col = "grey30")
legend("bottomright", bty = "n", cex = 0.8,
       legend = c(paste0("vertex ", track), "one run (solid)", "mean of 50 runs (dashed)",
                  "Eq. 7: 2 m0 t / n0", "exact: (s0 + 2 m0 t) / n0", "t < n0 (excluded)"),
       col = c(cols, "grey40", "grey40", "black", "grey30", "grey90"),
       lty = c(1, 1, 1, 1, 1, 2, 1, 3, NA), lwd = c(1, 1, 1, 1, 1, 2, 2.5, 2, NA),
       pch = c(rep(NA, 8), 15), pt.cex = 2)
dev.off()

# ---------- 4. Visual check of every fit (best model vs theoretical model) ----------
pdf("results/figures/fig4_fits.pdf", width = 10, height = 7.5)
par(mfrow = c(3, 4), mar = c(4, 4, 2.5, 1))
theo <- c(BA = "1", RA = "4", NG = "0")
for (v in c("BA", "RA", "NG")) for (j in 1:4) {
  ti <- track[j]; key <- paste0(v, "_", ti)
  t <- if (v == "NG") 1000:1e5 else ti:1e5
  y <- switch(v, BA = mr$ba$ts[t, j] * sqrt(ti), RA = mr$ra$ts[t, j] + log(5 + ti - 1) - 1,
              NG = mr$ng$ts[t, j])
  f <- an$fits_main[[key]]
  bm <- f$model[which.min(f$AIC)]
  pb <- unlist(f[f$model == bm, c("a", "b", "c")])
  pt <- unlist(f[f$model == theo[v], c("a", "b", "c")])
  i <- if (v == "NG") round(seq(1, length(t), length.out = 1500)) else lidx(seq_along(t))
  plot(t[i], y[i], type = "l", col = "grey50", log = switch(v, BA = "xy", RA = "x", NG = ""),
       xlab = "t", ylab = switch(v, BA = "k'(t)", RA = "k''(t)", NG = "k(t)"),
       main = paste0(v, ", ", if (v == "NG") "vertex " else "t_i = ", ti), cex.main = 0.95)
  lines(t[i], f_model(bm, pb, t[i]), col = "red", lwd = 2)
  lines(t[i], f_model(theo[v], pt, t[i]), col = "blue", lwd = 2, lty = 2)
  legend("topleft", bty = "n", cex = 0.75, legend = c("data", paste("best:", bm), paste("model", theo[v])),
         col = c("grey50", "red", "blue"), lty = c(1, 1, 2), lwd = c(1, 2, 2))
}
dev.off()

# ---------- 5. Degree distributions ----------
emp <- function(x) { tb <- table(x); data.frame(k = as.numeric(names(tb)), p = as.numeric(tb) / length(x)) }
pdf("results/figures/fig5_degdist.pdf", width = 11, height = 3.8)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
# BA, log-log
d <- emp(mr$ba$deg); fd <- an$dd_main$BA; k <- 1:max(d$k)
plot(d$k, d$p, log = "xy", pch = 16, cex = 0.5, col = "grey40", xlab = "k", ylab = "p(k)",
     main = "BA (log-log)", ylim = c(1e-6, 1))
lines(k, pmf_model("Exact BA", fd$par, k, fd$kmax), col = "red", lwd = 2)
lines(k, pmf_model("Trunc. zeta", fd$par, k, fd$kmax), col = "blue", lwd = 2, lty = 2)
lines(k, pmf_model("Zeta(3)", fd$par, k, fd$kmax), col = "darkgreen", lwd = 2, lty = 3)
legend("bottomleft", bty = "n", cex = 0.8, col = c("red", "blue", "darkgreen"), lty = 1:3, lwd = 2,
       legend = c("exact BA 4/(k(k+1)(k+2))", sprintf("trunc. zeta (gamma = %.2f)", fd$par[["gamma_t"]]),
                  "zeta, gamma = 3"))
# RA, semi-log
d <- emp(mr$ra$deg); fd <- an$dd_main$RA; k <- 1:max(d$k)
plot(d$k, d$p, log = "y", pch = 16, col = "grey40", xlab = "k", ylab = "p(k)",
     main = "RA (semi-log)", ylim = c(1e-6, 1))
lines(k, pmf_model("Geometric", fd$par, k, fd$kmax), col = "red", lwd = 2)
lines(k, (1 - exp(-1))^1 * exp(-(k - 1)), col = "blue", lwd = 2, lty = 2)
lines(k, pmf_model("Zeta", fd$par, k, fd$kmax), col = "darkgreen", lwd = 2, lty = 3)
legend("topright", bty = "n", cex = 0.8, col = c("red", "blue", "darkgreen"), lty = 1:3, lwd = 2,
       legend = c(sprintf("geometric, q = %.3f (MLE)", fd$par[["q"]]),
                  "geometric, q = 1 - exp(-1/m0)", "best zeta"))
# NG, linear, three times
plot(NA, xlim = c(0, 320), ylim = c(0, 0.2), xlab = "k", ylab = "p(k)", main = "NG (three times)")
cs <- c("1000" = "#1b9e77", "10000" = "#d95f02", "1e+05" = "#7570b3", "100000" = "#7570b3")
for (s in names(mr$ng$snaps)) {
  d <- emp(mr$ng$snaps[[s]]); fd <- an$dd_main[[paste0("NG_", s)]]; k <- 1:320
  points(d$k, d$p, pch = 16, cex = 0.5, col = cs[s])
  lines(k, pmf_model("Poisson", fd$par, k, fd$kmax), col = cs[s], lwd = 2)
}
legend("topright", bty = "n", cex = 0.8, col = cs[1:3], lwd = 2, pch = 16,
       legend = paste0("t = ", c("1e3", "1e4", "1e5"), " + Poisson MLE"))
dev.off()
