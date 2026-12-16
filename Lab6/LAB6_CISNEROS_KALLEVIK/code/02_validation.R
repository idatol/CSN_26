# ============================================
# Lab 6 - Network dynamics
# 02: checks of the simulators and of model selection
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
library(igraph)
library(parallel)
dir.create("results", showWarnings = FALSE)

# ---------- 1. Toy examples by hand vs exact formulas vs Monte Carlo ----------
# BA from K2 (s0 = 2), vertex arriving at t = 1:
#   t = 2 -> 1 + 1/4 = 1.25 ; t = 3 -> 1.25 * (1 + 1/6) = 1.4583
# RA from 2 vertices, vertex arriving at t = 1:
#   t = 2 -> 1 + 1/3 = 1.3333 ; t = 3 -> 1 + 1/3 + 1/4 = 1.5833
# NG ring of 5 (s0 = 10), any vertex: t = 1 -> (10 + 2)/5 = 2.4 ; t = 2 -> 2.8
set.seed(1)
n_mc <- 20000
mc_ba <- replicate(n_mc, sim_growth(2, 1, 3, track = 1, pref = TRUE)$ts[2:3, 1])
mc_ra <- replicate(n_mc, sim_growth(2, 1, 3, track = 1, pref = FALSE)$ts[2:3, 1])
mc_ng <- replicate(n_mc, sim_nogrowth(5, 1, 2, track = 1, snaps = 0)$ts[1:2, 1])
toy <- data.frame(
  model = rep(c("BA", "RA", "NG"), each = 2),
  t     = c(2, 3, 2, 3, 1, 2),
  hand  = c(1.25, 1.25 * 7 / 6, 4 / 3, 4 / 3 + 1 / 4, 2.4, 2.8),
  exact = c(exact_ba(2:3, 1, 2), exact_ra(2:3, 1, 2, 1), exact_ng(1:2, 5, 1, 10)),
  mc    = c(rowMeans(mc_ba), rowMeans(mc_ra), rowMeans(mc_ng)),
  mc_se = c(apply(mc_ba, 1, sd), apply(mc_ra, 1, sd), apply(mc_ng, 1, sd)) / sqrt(n_mc))
toy$z <- (toy$mc - toy$exact) / toy$mc_se
toy

# ---------- 2. Invariants of medium runs ----------
# sum of degrees, simple graph, degrees match the edge list, min degree
set.seed(2)
inv <- data.frame()
for (m0 in c(1, 2, 4)) {
  ba <- sim_growth(5, m0, 5000, pref = TRUE)
  ra <- sim_growth(5, m0, 5000, pref = FALSE)
  ng <- sim_nogrowth(1000, m0, 5000, snaps = 0)
  for (x in list(list("BA", ba), list("RA", ra), list("NG", ng))) {
    s <- x[[2]]
    g <- graph_from_edgelist(s$edges, directed = FALSE)
    inv <- rbind(inv, data.frame(
      model = x[[1]], m0 = m0,
      sum_ok = sum(s$deg) == s$s0 + 2 * m0 * 5000,
      simple = is_simple(g),
      deg_ok = all(degree(g) == s$deg),
      min_deg = min(s$deg)))
  }
}
inv

# ---------- 3. Model selection recovery on synthetic time series ----------
# true curves close to what we expect, n = 1e5 points
# noise: iid N(0, 1) and a random walk 
t_syn <- 1:1e5
true_par <- list("0" = c(0.002), "1" = c(1), "2" = c(1, 0.7), "3" = c(1, 3e-5), "4" = c(1, 4),
                 "0+" = c(0.002, 2), "1+" = c(1, 5), "2+" = c(1, 0.7, 5), "3+" = c(1, 3e-5, 5),
                 "4+" = c(1, 4, 5))
one_rec <- function(job) {
  set.seed(job$seed)
  mu <- f_model(job$model, true_par[[job$model]], t_syn)
  e <- if (job$noise == "iid") rnorm(length(t_syn)) else cumsum(rnorm(length(t_syn), sd = 0.01))
  ft <- fit_ts(t_syn, mu + e)
  data.frame(model = job$model, noise = job$noise, seed = job$seed,
             best = ft$model[which.min(ft$AIC)],
             d_true = ft$dAIC[ft$model == job$model])
}
jobs <- list()
for (m in model_names) for (nz in c("iid", "rw")) for (r in 1:10)
  jobs[[length(jobs) + 1]] <- list(model = m, noise = nz, seed = 1000 + r)

t0 <- Sys.time()
cl <- makeCluster(8)
invisible(clusterEvalQ(cl, source("01_functions.R")))
clusterExport(cl, c("t_syn", "true_par"))
rec <- do.call(rbind, parLapply(cl, jobs, one_rec))
stopCluster(cl)
time_rec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))


rec_tab <- aggregate(cbind(hit = best == model, hit2 = d_true < 2) ~ model + noise, rec, mean)
rec_tab$median_d_true <- aggregate(d_true ~ model + noise, rec, median)$d_true
rec_tab

# ---------- 4. Degree distribution recovery ----------
# 10 samples of N = 1e5 from each known distribution
r_dpois <- function(n, lambda) { x <- rpois(n * 2, lambda); x <- x[x > 0]; while (length(x) < n) { y <- rpois(n, lambda); x <- c(x, y[y > 0]) }; x[1:n] }
r_ba <- function(n) floor((-1 + sqrt(1 + 8 / runif(n))) / 2)
gens <- list(
  "Poisson"   = function(n) r_dpois(n, 2),
  "Geometric" = function(n) rgeom(n, 0.5) + 1,
  "Zeta(3)"   = function(n) rzeta(n, shape = 2),
  "Exact BA"  = function(n) r_ba(n))
set.seed(3)
drec <- data.frame()
for (nm in names(gens)) for (r in 1:10) {
  fd <- fit_degdist(gens[[nm]](1e5))
  o <- order(fd$tab$AICc)
  drec <- rbind(drec, data.frame(true = nm, rep = r, best = fd$tab$model[o[1]],
                                 second = fd$tab$model[o[2]], gap = fd$tab$dAICc[o[2]],
                                 d_true = fd$tab$dAICc[fd$tab$model == nm],
                                 gamma = fd$par[["gamma"]], gamma_t = fd$par[["gamma_t"]]))
}
drec_tab <- aggregate(cbind(hit = best == true, hit2 = d_true < 2) ~ true, drec, mean)
drec_tab$second_mode <- tapply(drec$second, drec$true, function(z) names(which.max(table(z))))[drec_tab$true]
drec_tab$median_gap <- tapply(drec$gap, drec$true, median)[drec_tab$true]
drec_tab

aggregate(cbind(gamma, gamma_t) ~ true, drec, function(z) c(mean = mean(z), sd = sd(z)))

saveRDS(list(toy = toy, inv = inv, rec = rec, rec_tab = rec_tab, time_rec = time_rec,
             drec = drec, drec_tab = drec_tab), "results/validation.rds")
