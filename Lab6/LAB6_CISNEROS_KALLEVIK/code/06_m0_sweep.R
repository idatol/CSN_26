# ============================================
# Lab 6 - Network dynamics
# 06: does the theory scale with m0? (m0 = 1, 2, 4; 20 replicates each)
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
library(parallel)

track <- c(1, 10, 100, 1000)
jobs <- expand.grid(m0 = c(1, 2, 4), r = 1:20)

# ---------- 1. One replicate for one m0 ----------
one_m0 <- function(i) {
  m0 <- jobs$m0[i]
  ba <- sim_growth(5, m0, 1e5, track, pref = TRUE)
  ra <- sim_growth(5, m0, 1e5, track, pref = FALSE)
  out <- data.frame()
  for (j in 1:4) {
    ti <- track[j]; t <- ti:1e5
    y <- ba$ts[t, j] * sqrt(ti)
    a1 <- sum(sqrt(t) * y) / sum(t)
    b2 <- fit_cl(data.frame(t = t, y = y), function(t, th) t^th,
                 c(10^seq(-4, -1, length.out = 40), seq(0.11, 2.5, by = 0.01)), FALSE)
    y <- ra$ts[t, j] + m0 * log(5 + ti - 1) - m0
    f4 <- fit_cl(data.frame(t = t, y = y), function(t, th) log(t + th),
                 -min(t) + 10^seq(-4, 8, length.out = 300), FALSE)
    out <- rbind(out, data.frame(m0 = m0, r = jobs$r[i], ti = ti, a1_ba = a1, b2_ba = b2[["th"]],
                                 a4_ra = f4[["a"]], d1_ra = f4[["th"]]))
  }
  # geometric on k - m0 + 1 (support starts at 1)
  x <- ra$deg - m0 + 1
  out$q_ra <- length(x) / sum(x)
  out
}

# ---------- 2. Run ----------
t0 <- Sys.time()
cl <- makeCluster(8)
clusterSetRNGStream(cl, 7)
invisible(clusterEvalQ(cl, source("01_functions.R")))
clusterExport(cl, c("track", "jobs"))
sw <- do.call(rbind, parLapply(cl, seq_len(nrow(jobs)), one_m0))
stopCluster(cl)
time_sweep <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

# ---------- 3. Summary vs predictions ----------
# BA: a1 exact = m0 * sqrt(ti) * Gamma(ti + s0/(2 m0)) / Gamma(ti + s0/(2 m0) + 1/2) (approx, s0 = 20)
agg <- aggregate(cbind(a1_ba, b2_ba, a4_ra, d1_ra, q_ra) ~ m0 + ti, sw, mean)
agg_sd <- aggregate(cbind(a1_ba, b2_ba, a4_ra, d1_ra, q_ra) ~ m0 + ti, sw, sd)
off <- 20 / (2 * agg$m0)
agg$a1_pred <- agg$m0 * sqrt(agg$ti) * exp(lgamma(agg$ti + off) - lgamma(agg$ti + off + 0.5))
agg$q_guide <- 1 - exp(-1 / agg$m0)
agg$q_exact <- 1 / (agg$m0 + 1)
agg
agg_sd

saveRDS(list(sw = sw, agg = agg, agg_sd = agg_sd, time = time_sweep), "results/m0_sweep.rds")
