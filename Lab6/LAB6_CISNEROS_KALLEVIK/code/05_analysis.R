# ============================================
# Lab 6 - Network dynamics
# 05: model selection (main run, ensemble mean, exact curve) + summaries of replicates
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
mr <- readRDS("results/main_runs.rds")
rp <- readRDS("results/replicates.rds")
track <- c(1, 10, 100, 1000)
variants <- c("BA", "RA", "NG")
n0 <- c(BA = 5, RA = 5, NG = 1000); s0 <- c(BA = 20, RA = 20, NG = 2000)

# rescaled series of the guide: k' (BA), k'' (RA), k (NG)
resc <- function(v, y, ti) switch(v, BA = y * sqrt(ti), RA = y + log(5 + ti - 1) - 1, NG = y)
# BA and RA from ti to tmax; NG from n0 to tmax (guide: t >= n0)
t_of <- function(v, ti) if (v == "NG") 1000:1e5 else ti:1e5
exact_of <- function(v, t, ti) switch(v,
  BA = exact_ba(t, ti, 20), RA = exact_ra(t, ti, 5, 1), NG = exact_ng(t, 1000, 1, 2000))

# ---------- 1. Model selection on the main run  ----------
t0 <- Sys.time()
fits_main <- list(); fits_ens <- list(); fits_exact <- list()
for (v in variants) for (j in 1:4) {
  ti <- track[j]; t <- t_of(v, ti); key <- paste0(v, "_", ti)
  fits_main[[key]]  <- fit_ts(t, resc(v, mr[[tolower(v)]]$ts[t, j], ti))
  # ---------- 2. Same on the mean of the 50 replicates and on the exact expectation ----------
  fits_ens[[key]]   <- fit_ts(t, resc(v, rp$ens_mean[[v]][t, j], ti))
  fits_exact[[key]] <- fit_ts(t, resc(v, exact_of(v, t, ti), ti))
}
time_fit <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

best_of <- function(f) f$model[which.min(f$AIC)]
sel <- data.frame(series = names(fits_main),
                  main = sapply(fits_main, best_of),
                  ensemble = sapply(fits_ens, best_of),
                  exact_minRSS = sapply(fits_exact, function(f) f$model[which.min(f$RSS + 1e-9 * f$p)]))
sel

# ---------- 3. Analytical predictions for the parameters ----------
# BA, model 1 on k': a_i = sqrt(ti) * Gamma(ti + s0/2) / Gamma(ti + (s0+1)/2) (mean-field: 1)
a_ba_exact <- sqrt(track) * exp(lgamma(track + 10) - lgamma(track + 10.5))
# RA, model 4+ on k'': a = 1, d1 = n0 - 1/2, d2 = log((n0 + ti - 1) / (n0 + ti - 1/2))
d2_ra_exact <- log((5 + track - 1) / (5 + track - 0.5))
pred <- data.frame(ti = track, a_ba_exact = a_ba_exact, d1_ra = 4.5, d2_ra = d2_ra_exact)
pred

# ---------- 4. Exact vs mean-field vs ensemble mean  ----------
checks <- c(1e2, 1e3, 1e4, 1e5)
err <- data.frame()
for (v in variants) for (j in 1:4) for (tc in checks) {
  ti <- track[j]
  if (v != "NG" && tc <= ti) next
  mf <- switch(v, BA = sqrt(tc / ti),
               RA = log(1 + tc - 1) - log(5 + ti - 1) + 1,
               NG = 2 * tc / 1000)
  mf_slides <- if (v == "RA") log(5 + tc - 1) - log(5 + ti - 1) + 1 else NA
  ex <- exact_of(v, tc, ti)
  m <- rp$ens_mean[[v]][tc, j]; s <- rp$ens_sd[[v]][tc, j]
  err <- rbind(err, data.frame(variant = v, ti = ti, t = tc, mean_field = mf, mf_slides = mf_slides,
                               exact = ex, ens_mean = m, ens_sd = s,
                               relerr_mf = (mf - ex) / ex,
                               z = (m - ex) / (s / sqrt(rp$R))))
}
err

# ---------- 5. Replicates: winners and parameters of the time series ----------
reps <- rp$reps
win_ts <- data.frame()
par_ts <- data.frame()
for (key in names(fits_main)) {
  v <- sub("_.*", "", key)
  bests <- sapply(reps, function(x) best_of(x$ts_fits[[key]]))
  theo <- switch(v, BA = "1", RA = "4", NG = "0")
  theo_d2 <- sapply(reps, function(x) {
    f <- x$ts_fits[[key]]
    min(f$dAIC[f$model %in% c(theo, paste0(theo, "+"))])
  })
  tab <- table(factor(bests, levels = model_names))
  win_ts <- rbind(win_ts, data.frame(series = key, t(as.matrix(tab)), check.names = FALSE,
                                     theo_within2 = mean(theo_d2 < 2)))
  g <- function(m, col) sapply(reps, function(x) x$ts_fits[[key]][x$ts_fits[[key]]$model == m, col])
  par_ts <- rbind(par_ts, data.frame(
    series = key,
    b2_mean = mean(g("2", "b")), b2_sd = sd(g("2", "b")),
    a1_mean = mean(g("1", "a")), a1_sd = sd(g("1", "a")),
    a4_mean = mean(g("4", "a")), a4_sd = sd(g("4", "a")),
    d4_mean = mean(g("4", "b")), d4_sd = sd(g("4", "b")),
    a0p_mean = mean(g("0+", "a")), a0p_sd = sd(g("0+", "a")),
    d0p_mean = mean(g("0+", "b")), d0p_sd = sd(g("0+", "b"))))
}
win_ts
par_ts

# ---------- 6. Degree distribution: main run ----------
dd_main <- list(BA = fit_degdist(mr$ba$deg), RA = fit_degdist(mr$ra$deg))
for (s in names(mr$ng$snaps)) dd_main[[paste0("NG_", s)]] <- fit_degdist(mr$ng$snaps[[s]])
lapply(dd_main, function(x) x$tab)
sapply(dd_main, function(x) x$par)
disp_main <- sapply(mr$ng$snaps, function(x) var(x) / mean(x))
disp_main

# ---------- 7. Degree distribution: replicates ----------
dd_names <- names(reps[[1]]$dd)
mods <- reps[[1]]$dd$BA$tab$model
win_dd <- data.frame(); win_dd6 <- data.frame(); par_dd <- data.frame()
for (k in dd_names) {
  b7 <- sapply(reps, function(x) mods[which.min(x$dd[[k]]$tab$AICc)])
  b6 <- sapply(reps, function(x) mods[which.min(x$dd[[k]]$tab$AICc[1:6])])
  win_dd  <- rbind(win_dd,  data.frame(dist = k, t(as.matrix(table(factor(b7, levels = mods)))), check.names = FALSE))
  win_dd6 <- rbind(win_dd6, data.frame(dist = k, t(as.matrix(table(factor(b6, levels = mods[1:6])))), check.names = FALSE))
  P <- sapply(reps, function(x) x$dd[[k]]$par)
  par_dd <- rbind(par_dd, data.frame(dist = k, par = rownames(P), mean = rowMeans(P), sd = apply(P, 1, sd)))
}
win_dd
win_dd6
par_dd
disp_reps <- sapply(reps, `[[`, "disp")
data.frame(t = rownames(disp_reps), mean = rowMeans(disp_reps), sd = apply(disp_reps, 1, sd))

# ---------- 8. Age vs degree (Spearman) over replicates ----------
rho <- sapply(reps, function(x) x$spear[, "rho"])
pv  <- sapply(reps, function(x) x$spear[, "p"])
spear_reps <- data.frame(variant = rownames(rho), rho_mean = rowMeans(rho), rho_sd = apply(rho, 1, sd),
                         frac_p05 = rowMeans(pv < 0.05), max_p = apply(pv, 1, max))
spear_reps

saveRDS(list(fits_main = fits_main, fits_ens = fits_ens, fits_exact = fits_exact, sel = sel,
             pred = pred, err = err, win_ts = win_ts, par_ts = par_ts,
             dd_main = dd_main, disp_main = disp_main, win_dd = win_dd, win_dd6 = win_dd6,
             par_dd = par_dd, disp_reps = disp_reps, spear_reps = spear_reps,
             time_fit = time_fit), "results/analysis.rds")
