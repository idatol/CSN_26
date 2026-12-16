# ============================================
# Lab 6 - Network dynamics
# 04: 50 independent replicates of each variant (8 cores)
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
library(parallel)
dir.create("results", showWarnings = FALSE)

R <- 50
n_cores <- 8
track <- c(1, 10, 100, 1000)

# ---------- 1. One replicate: simulate, fit time series and degree distributions ----------
one_rep <- function(r) {
  ba <- sim_growth(5, 1, 1e5, track, pref = TRUE)
  ra <- sim_growth(5, 1, 1e5, track, pref = FALSE)
  ng <- sim_nogrowth(1000, 1, 1e5, track, snaps = c(1e3, 1e4, 1e5))
  ts_fits <- list()
  for (j in 1:4) {
    ti <- track[j]
    t <- ti:1e5
    ts_fits[[paste0("BA_", ti)]] <- fit_ts(t, ba$ts[t, j] * sqrt(ti))
    ts_fits[[paste0("RA_", ti)]] <- fit_ts(t, ra$ts[t, j] + log(5 + ti - 1) - 1)
    t <- 1000:1e5
    ts_fits[[paste0("NG_", ti)]] <- fit_ts(t, ng$ts[t, j])
  }
  dd <- list(BA = fit_degdist(ba$deg), RA = fit_degdist(ra$deg))
  for (s in names(ng$snaps)) dd[[paste0("NG_", s)]] <- fit_degdist(ng$snaps[[s]])
  disp <- sapply(ng$snaps, function(x) var(x) / mean(x))
  spear <- rbind(BA = age_degree(ba$deg[-(1:5)]), RA = age_degree(ra$deg[-(1:5)]),
                 NG = age_degree(ng$deg))
  list(r = r, ts_fits = ts_fits, dd = lapply(dd, function(x) list(par = x$par, tab = x$tab, kmax = x$kmax)),
       disp = disp, spear = spear,
       ts = list(BA = ba$ts, RA = ra$ts, NG = ng$ts))
}


one_block <- function(rs) {
  out <- list(); S1 <- NULL; S2 <- NULL
  for (r in rs) {
    x <- one_rep(r)
    if (is.null(S1)) { S1 <- lapply(x$ts, function(m) 0 * m); S2 <- S1 }
    for (v in names(x$ts)) {
      m <- x$ts[[v]]; m[is.na(m)] <- 0
      S1[[v]] <- S1[[v]] + m
      S2[[v]] <- S2[[v]] + m^2
    }
    x$ts <- NULL
    out[[length(out) + 1]] <- x
  }
  list(reps = out, S1 = S1, S2 = S2)
}

# ---------- 2. Run in parallel (L'Ecuyer streams, reproducible) ----------
blocks <- split(1:R, rep(1:n_cores, length.out = R))
t0 <- Sys.time()
cl <- makeCluster(n_cores)
clusterSetRNGStream(cl, 2026)
invisible(clusterEvalQ(cl, source("01_functions.R")))
clusterExport(cl, c("track", "one_rep"))
res <- parLapply(cl, blocks, one_block)
stopCluster(cl)
time_reps <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
time_reps

# ---------- 3. Join blocks ----------
reps <- do.call(c, lapply(res, `[[`, "reps"))
S1 <- res[[1]]$S1; S2 <- res[[1]]$S2
for (b in res[-1]) for (v in names(S1)) { S1[[v]] <- S1[[v]] + b$S1[[v]]; S2[[v]] <- S2[[v]] + b$S2[[v]] }
ens_mean <- lapply(S1, function(m) m / R)
ens_sd <- lapply(names(S1), function(v) sqrt((S2[[v]] - S1[[v]]^2 / R) / (R - 1)))
names(ens_sd) <- names(S1)
for (v in c("BA", "RA")) for (j in 2:4) {
  ens_mean[[v]][1:(track[j] - 1), j] <- NA
  ens_sd[[v]][1:(track[j] - 1), j] <- NA
}

saveRDS(list(reps = reps, ens_mean = ens_mean, ens_sd = ens_sd, R = R,
             time = time_reps, n_cores = n_cores), "results/replicates.rds")
