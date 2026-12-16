# ============================================
# Lab 6 - Network dynamics
# 03: main simulation of the three variants + data files
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
dir.create("../data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# ---------- 1. Parameters (fixed before running) ----------
pars <- list(
  BA = list(n0 = 5, m0 = 1, tmax = 1e5, init = "K5"),
  RA = list(n0 = 5, m0 = 1, tmax = 1e5, init = "K5"),
  NG = list(n0 = 1000, m0 = 1, tmax = 1e5, init = "ring"))
track <- c(1, 10, 100, 1000)
snaps <- c(1e3, 1e4, 1e5)

# ---------- 2. Run (one seed) ----------
set.seed(2026)
tm <- c()
tm["BA"] <- system.time(ba <- sim_growth(5, 1, 1e5, track, pref = TRUE))[["elapsed"]]
tm["RA"] <- system.time(ra <- sim_growth(5, 1, 1e5, track, pref = FALSE))[["elapsed"]]
tm["NG"] <- system.time(ng <- sim_nogrowth(1000, 1, 1e5, track, snaps))[["elapsed"]]
tm

# ---------- 3. Data files (degree sequence + 4 time series per variant) ----------
write_variant <- function(sim, name) {
  writeLines(as.character(sim$deg), sprintf("../data/%s_degree_sequence.txt", name))
  for (j in seq_along(sim$track)) {
    ti <- sim$track[j]
    t <- if (name == "NG") 1:sim$tmax else ti:sim$tmax
    lab <- if (name == "NG") "vertex" else "ti"
    write.table(data.frame(t = t, k = sim$ts[t, j]),
                sprintf("../data/%s_timeseries_%s%d.txt", name, lab, ti),
                row.names = FALSE, quote = FALSE)
  }
}
write_variant(ba, "BA")
write_variant(ra, "RA")
write_variant(ng, "NG")
# snapshots before tmax 
for (s in setdiff(names(ng$snaps), "100000"))
  writeLines(as.character(ng$snaps[[s]]), sprintf("../data/NG_degree_sequence_t%s.txt", s))
list.files("../data")

# ---------- 4. Quick summary ----------
summ <- data.frame(
  variant = c("BA", "RA", "NG"),
  N = c(length(ba$deg), length(ra$deg), length(ng$deg)),
  E = c(sum(ba$deg), sum(ra$deg), sum(ng$deg)) / 2,
  kmin = c(min(ba$deg), min(ra$deg), min(ng$deg)),
  kmax = c(max(ba$deg), max(ra$deg), max(ng$deg)),
  mean_k = c(mean(ba$deg), mean(ra$deg), mean(ng$deg)))
summ
ng$n_reject

# age (arrival order) vs final degree
spear <- rbind(BA = age_degree(ba$deg[-(1:5)]), RA = age_degree(ra$deg[-(1:5)]),
               NG = age_degree(ng$deg))
spear

saveRDS(list(ba = ba[c("deg", "ts", "track", "n0", "m0", "tmax", "s0")],
             ra = ra[c("deg", "ts", "track", "n0", "m0", "tmax", "s0")],
             ng = ng[c("deg", "ts", "track", "n0", "m0", "tmax", "s0", "snaps", "n_reject")],
             pars = pars, summ = summ, spear = spear, time = tm),
        "results/main_runs.rds")
