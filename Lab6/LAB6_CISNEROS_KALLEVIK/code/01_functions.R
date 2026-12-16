# ============================================
# Lab 6 - Network dynamics
# 01: simulation and fitting functions
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

library(stats4)
library(VGAM)

# ---------- 1. Simulation ----------

# growth + pref (pref = TRUE) or random (pref = FALSE) attachment
# start: complete graph K_n0, track = arrival times
sim_growth <- function(n0, m0, tmax, track = c(1, 10, 100, 1000), pref = TRUE) {
  n_max <- n0 + tmax
  deg <- integer(n_max)
  deg[1:n0] <- n0 - 1
  init <- combn(n0, 2)
  s0 <- 2 * ncol(init)
  stubs <- integer(s0 + 2 * m0 * tmax)
  stubs[1:s0] <- as.vector(init)
  s <- s0
  ids <- n0 + track
  ts <- matrix(NA_integer_, tmax, length(track))
  for (t in 1:tmax) {
    v <- n0 + t
    if (pref) {
      picks <- integer(0)
      while (length(picks) < m0) {
        u <- stubs[sample.int(s, 1)]
        if (!(u %in% picks)) picks <- c(picks, u)
      }
    } else {
      picks <- sample.int(v - 1, m0)
    }
    deg[picks] <- deg[picks] + 1L
    deg[v] <- m0
    stubs[(s + 1):(s + 2 * m0)] <- as.vector(rbind(picks, v))
    s <- s + 2 * m0
    ts[t, ] <- deg[ids]
  }
  # NA before each vertex exists
  for (j in seq_along(track)) if (track[j] > 1) ts[1:(track[j] - 1), j] <- NA
  list(deg = deg, ts = ts, track = track, n0 = n0, m0 = m0, tmax = tmax, s0 = s0,
       edges = matrix(stubs, ncol = 2, byrow = TRUE))
}

# no growth + pref: ring of n0 vertices, at each t a random vertex gets m0 edges
# snaps = times where the degree sequence is saved
sim_nogrowth <- function(n0, m0, tmax, track = c(1, 10, 100, 1000), snaps = c(1e3, 1e4, 1e5)) {
  deg <- rep(2L, n0)
  nb <- lapply(1:n0, function(i) c(if (i == 1) n0 else i - 1, if (i == n0) 1 else i + 1))
  s0 <- 2 * n0
  stubs <- integer(s0 + 2 * m0 * tmax)
  stubs[1:s0] <- as.vector(rbind(1:n0, c(2:n0, 1)))
  s <- s0
  ts <- matrix(NA_integer_, tmax, length(track))
  snap_deg <- list()
  n_reject <- 0
  for (t in 1:tmax) {
    u <- sample.int(n0, 1)
    # skip vertices that cannot get m0 new neighbours
    while (length(nb[[u]]) > n0 - 1 - m0) u <- sample.int(n0, 1)
    picks <- integer(0)
    while (length(picks) < m0) {
      w <- stubs[sample.int(s, 1)]
      if (w != u && !(w %in% picks) && !(w %in% nb[[u]])) picks <- c(picks, w)
      else n_reject <- n_reject + 1
    }
    nb[[u]] <- c(nb[[u]], picks)
    for (w in picks) nb[[w]] <- c(nb[[w]], u)
    deg[u] <- deg[u] + m0
    deg[picks] <- deg[picks] + 1L
    stubs[(s + 1):(s + 2 * m0)] <- as.vector(rbind(u, picks))
    s <- s + 2 * m0
    ts[t, ] <- deg[track]
    if (t %in% snaps) snap_deg[[as.character(t)]] <- deg
  }
  list(deg = deg, ts = ts, track = track, n0 = n0, m0 = m0, tmax = tmax, s0 = s0,
       snaps = snap_deg, n_reject = n_reject, edges = matrix(stubs, ncol = 2, byrow = TRUE))
}

# ---------- 2. Exact expectations (to compare with mean-field) ----------

# BA with m0 = 1: E[k(s)] = E[k(s-1)] * (1 + 1/(s0 + 2(s-1)))
exact_ba <- function(t, ti, s0) {
  out <- numeric(length(t))
  for (j in seq_along(t)) {
    s <- if (t[j] > ti) (ti + 1):t[j] else integer(0)
    out[j] <- exp(sum(log1p(1 / (s0 + 2 * (s - 1)))))
  }
  out
}

# random attachment: E[k(t)] = m0 + sum m0/(n0 + s - 1)
exact_ra <- function(t, ti, n0, m0) {
  cs <- cumsum(c(0, m0 / (n0 + (ti + 1):max(t) - 1)))
  m0 + cs[t - ti + 1]
}

# no growth: all vertices equal by symmetry
exact_ng <- function(t, n0, m0, s0) (s0 + 2 * m0 * t) / n0

# ---------- 3. Time series models (guide, sec 1.2) ----------

aic_nls <- function(rss, n, p) n * log(2 * pi) + n * log(rss / n) + n + 2 * (p + 1)

model_names <- c("0", "1", "2", "3", "4", "0+", "1+", "2+", "3+", "4+")
model_np    <- c(1, 1, 2, 2, 2, 2, 2, 3, 3, 3)

# predicted values for each model
f_model <- function(m, p, t) {
  switch(m,
    "0"  = p[1] * t,
    "1"  = p[1] * sqrt(t),
    "2"  = p[1] * t^p[2],
    "3"  = p[1] * exp(p[2] * t),
    "4"  = p[1] * log(t + p[2]),
    "0+" = p[1] * t + p[2],
    "1+" = p[1] * sqrt(t) + p[2],
    "2+" = p[1] * t^p[2] + p[3],
    "3+" = p[1] * exp(p[2] * t) + p[3],
    "4+" = p[1] * log(t + p[2]) + p[3])
}

# RSS after least squares on x 
rss_prof <- function(x, y, plus) {
  if (plus) { x <- x - mean(x); y <- y - mean(y) }
  sum(y^2) - sum(x * y)^2 / sum(x^2)
}

# conditionally linear model: y = a g(t, th) (+ d)
# grid of th (on a subsample) -> best start -> nls plinear; if nls fails keep optimize() on the profile
fit_cl <- function(dat, g, grid, plus) {
  # start search on 2000 points only, final fit on all of them
  sub <- dat[unique(round(seq(1, nrow(dat), length.out = 2000))), ]
  r <- sapply(grid, function(th) rss_prof(g(sub$t, th), sub$y, plus))
  r[!is.finite(r)] <- Inf
  i <- which.min(r)
  edge <- i == 1 || i == length(grid)
  form <- if (plus) y ~ cbind(g(t, th), 1) else y ~ g(t, th)
  fit <- tryCatch(suppressWarnings(nls(form, dat, start = list(th = grid[i]), algorithm = "plinear",
                      control = nls.control(maxiter = 200))), error = function(e) NULL)
  if (!is.null(fit)) {
    cf <- coef(fit)
    th <- cf[["th"]]; conv <- TRUE
  } else {
    lo <- grid[max(i - 3, 1)]; hi <- grid[min(i + 3, length(grid))]
    th <- optimize(function(z) rss_prof(g(dat$t, z), dat$y, plus), c(lo, hi))$minimum
    conv <- FALSE
  }
  x <- g(dat$t, th)
  ab <- if (plus) coef(lm.fit(cbind(x, 1), dat$y)) else sum(x * dat$y) / sum(x^2)
  c(a = ab[[1]], th = th, d = if (plus) ab[[2]] else NA, conv = conv, edge = edge)
}

# fits the 10 models to (t, y); linear ones with lm (same least squares as nls)
fit_ts <- function(t, y) {
  dat <- data.frame(t = t, y = y)
  n <- length(y)
  res <- list(); flag <- list()
  l0  <- lm(y ~ 0 + t, dat)
  l1  <- lm(y ~ 0 + I(sqrt(t)), dat)
  l0p <- lm(y ~ t, dat)
  l1p <- lm(y ~ I(sqrt(t)), dat)
  res[["0"]]  <- c(coef(l0), NA, NA)
  res[["1"]]  <- c(coef(l1), NA, NA)
  res[["0+"]] <- c(coef(l0p)[2], coef(l0p)[1], NA)
  res[["1+"]] <- c(coef(l1p)[2], coef(l1p)[1], NA)
  for (m in names(res)) flag[[m]] <- "ok"
  # grids for b, c and d1
  g_b  <- c(10^seq(-4, -1, length.out = 40), seq(0.11, 2.5, by = 0.01))
  g_c  <- seq(-20, 20, length.out = 800) / max(t)
  g_d1 <- -min(t) + 10^seq(-4, 8, length.out = 300)
  specs <- list(
    "2"  = list(function(t, th) t^th, g_b, FALSE),
    "2+" = list(function(t, th) t^th, g_b, TRUE),
    "3"  = list(function(t, th) exp(th * t), g_c, FALSE),
    "3+" = list(function(t, th) exp(th * t), g_c, TRUE),
    "4"  = list(function(t, th) log(t + th), g_d1, FALSE),
    "4+" = list(function(t, th) log(t + th), g_d1, TRUE))
  for (m in names(specs)) {
    f <- fit_cl(dat, specs[[m]][[1]], specs[[m]][[2]], specs[[m]][[3]])
    res[[m]] <- unname(f[c("a", "th", "d")])
    flag[[m]] <- if (f[["edge"]] == 1) "boundary" else if (f[["conv"]] == 1) "ok" else "optimize"
  }
  # RSS and AIC with the guide formula
  out <- data.frame(model = model_names, p = model_np,
                    a = NA, b = NA, c = NA, RSS = NA, AIC = NA)
  for (i in seq_along(model_names)) {
    m <- model_names[i]
    p <- unname(res[[m]])
    out[i, c("a", "b", "c")] <- p
    if (!any(is.na(p[1:model_np[i]]))) {
      r <- sum((y - f_model(m, p, t))^2)
      out$RSS[i] <- r
      out$AIC[i] <- aic_nls(r, n, model_np[i])
    }
  }
  out$flag <- unlist(flag[model_names])
  out$s <- sqrt(out$RSS / (n - out$p))
  out$dAIC <- out$AIC - min(out$AIC, na.rm = TRUE)
  out
}

# ---------- 4. Degree distribution models  ----------

get_AICc <- function(m2logL, K, N) m2logL + 2 * K * N / (N - K - 1)

# 1-parameter MLE: if it fails (optimum on the bound) optimize() on [lower, upper]
fit1 <- function(mll, start, lower, upper) {
  f <- tryCatch(suppressWarnings(mle(mll, start = start, method = "L-BFGS-B",
                                     lower = lower, upper = upper)), error = function(e) NULL)
  if (!is.null(f)) {
    est <- coef(f)[[1]]; m <- f@min
  } else {
    o <- optimize(function(z) mll(z), c(lower, upper))
    est <- o$minimum; m <- o$objective
  }
  # boundary = estimate stuck at a bound (degenerate fit)
  list(est = est, min = m, bound = min(est - lower, upper - est) < 1e-4 * (upper - lower))
}

# 1 Poisson, 2 geometric, 3 zeta(3), 4 zeta, 5 trunc zeta, 6 trunc geometric (appendix)
# 7 exact BA pmf for m0 = 1 (0 parameters)
fit_degdist <- function(x) {
  N <- length(x); M <- sum(x); Mp <- sum(log(x)); C <- sum(lfactorial(x)); kmax <- max(x)
  # 1 displaced Poisson
  mll_pois <- function(lambda) -(M * log(lambda) - N * (lambda + log(1 - exp(-lambda))) - C)
  f1 <- fit1(mll_pois, list(lambda = M / N), 1e-8, 10 * kmax)
  # 2 displaced geometric
  mll_geom <- function(q) -((M - N) * log(1 - q) + N * log(q))
  f2 <- fit1(mll_geom, list(q = N / M), 1e-8, 1 - 1e-8)
  # 3 zeta gamma = 3 
  m2_z3 <- 2 * (3 * Mp + N * log(zeta(3)))
  # 4 zeta
  mll_zeta <- function(gamma) gamma * Mp + N * log(zeta(gamma))
  f4 <- fit1(mll_zeta, list(gamma = 2), 1.0000001, 20)
  # 5 right-truncated zeta, kmax = max degree (MLE)
  mll_tz <- function(gamma) gamma * Mp + N * log(sum((1:kmax)^(-gamma)))
  f5 <- fit1(mll_tz, list(gamma = min(max(f4$est, 0.01), 19)), 1e-6, 20)
  # 6 right-truncated geometric , kmax = max degree
  mll_tg <- function(c) -(N * (log(1 - exp(-c)) - log(exp(-c) * (1 - exp(-c * kmax)))) - c * M)
  f6 <- fit1(mll_tg, list(c = -log(1 - N / M)), 1e-8, 20)
  # 7 exact BA (m0 = 1): p(k) = 4 / (k(k+1)(k+2))
  m2_ba <- -2 * sum(log(4 / (x * (x + 1) * (x + 2))))
  fits <- list(f1, f2, NULL, f4, f5, f6, NULL)
  m2 <- c(2 * f1$min, 2 * f2$min, m2_z3, 2 * f4$min, 2 * f5$min, 2 * f6$min, m2_ba)
  K  <- c(1, 1, 0, 1, 2, 2, 0)
  aicc <- get_AICc(m2, K, N)
  list(N = N, M = M, kmax = kmax,
       par = c(lambda = f1$est, q = f2$est, gamma = f4$est, gamma_t = f5$est, c_t = f6$est),
       tab = data.frame(model = c("Poisson", "Geometric", "Zeta(3)", "Zeta",
                                  "Trunc. zeta", "Trunc. geom.", "Exact BA"),
                        K = K, m2logL = m2, AICc = aicc, dAICc = aicc - min(aicc),
                        bound = sapply(fits, function(f) if (is.null(f)) FALSE else f$bound)))
}

# pmf of each model on k 
pmf_model <- function(model, par, k, kmax) {
  switch(model,
    "Poisson"      = dpois(k, par[["lambda"]]) / (1 - exp(-par[["lambda"]])),
    "Geometric"    = (1 - par[["q"]])^(k - 1) * par[["q"]],
    "Zeta(3)"      = k^(-3) / zeta(3),
    "Zeta"         = k^(-par[["gamma"]]) / zeta(par[["gamma"]]),
    "Trunc. zeta"  = ifelse(k <= kmax, k^(-par[["gamma_t"]]) / sum((1:kmax)^(-par[["gamma_t"]])), 0),
    "Trunc. geom." = ifelse(k <= kmax, exp(-par[["c_t"]] * k) / sum(exp(-par[["c_t"]] * (1:kmax))), 0),
    "Exact BA"     = 4 / (k * (k + 1) * (k + 2)))
}

# Spearman between arrival order and final degree
age_degree <- function(deg) {
  ct <- suppressWarnings(cor.test(seq_along(deg), deg, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}
