# ============================================
# Lab 6 - Network dynamics
# 08: tables of the report 
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

source("01_functions.R")
va <- readRDS("results/validation.rds")
mr <- readRDS("results/main_runs.rds")
rp <- readRDS("results/replicates.rds")
an <- readRDS("results/analysis.rds")
sw <- readRDS("results/m0_sweep.rds")
dir.create("results/tables", showWarnings = FALSE)
track <- c(1, 10, 100, 1000)

# helpers: numbers and LaTeX rows
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
pm <- function(m, s, d = 2) paste0(f2(m, d), " $\\pm$ ", f2(s, d))
row <- function(...) paste0(paste(..., sep = " & "), " \\\\")
save_tab <- function(df, lines, name) {
  write.csv(df, sprintf("results/tables/%s.csv", name), row.names = FALSE)
  writeLines(lines, sprintf("results/tables/%s.tex", name))
}
lab_of <- function(key) {
  v <- sub("_.*", "", key); ti <- sub(".*_", "", key)
  paste0(v, if (v == "NG") ", vertex " else ", $t_i=", ti, if (v == "NG") "" else "$")
}

# ---------- 1. Parameters ----------
s <- mr$summ
t1 <- data.frame(variant = c("BA", "RA", "NG"), n0 = c(5, 5, 1000), m0 = 1,
                 init = c("$K_5$", "$K_5$", "ring"), s0 = c(20, 20, 2000), tmax = "$10^5$",
                 N = s$N, E = s$E, kmax = s$kmax, mean_k = f2(s$mean_k, 1), R = rp$R)
save_tab(t1, apply(t1, 1, function(r) do.call(row, as.list(r))), "tab1_params")

# ---------- 2. Validation ----------
toy <- va$toy
t2a <- data.frame(model = toy$model, t = toy$t, hand = f2(toy$hand, 4), exact = f2(toy$exact, 4),
                  mc = paste0(f2(toy$mc, 4), " (", f2(toy$mc_se, 4), ")"), z = f2(toy$z, 2))
save_tab(t2a, apply(t2a, 1, function(r) do.call(row, as.list(r))), "tab2a_toy")

rt <- va$rec_tab
rw_mode <- tapply(va$rec$best[va$rec$noise == "rw"], va$rec$model[va$rec$noise == "rw"],
                  function(z) paste(names(sort(table(z), decreasing = TRUE)), collapse = "/"))
t2b <- data.frame(model = model_names,
                  iid_hit = rt$hit[rt$noise == "iid"][match(model_names, rt$model[rt$noise == "iid"])],
                  iid_hit2 = rt$hit2[rt$noise == "iid"][match(model_names, rt$model[rt$noise == "iid"])],
                  rw_hit2 = rt$hit2[rt$noise == "rw"][match(model_names, rt$model[rt$noise == "rw"])],
                  rw_winners = rw_mode[model_names],
                  rw_dtrue = round(rt$median_d_true[rt$noise == "rw"][match(model_names, rt$model[rt$noise == "rw"])]))
save_tab(t2b, apply(t2b, 1, function(r) do.call(row, as.list(r))), "tab2b_recovery")

dr <- va$drec
t2c <- do.call(rbind, lapply(split(dr, dr$true), function(d) data.frame(
  true = d$true[1], hit = mean(d$best == d$true), hit2 = mean(d$d_true < 2),
  gamma = pm(mean(d$gamma), sd(d$gamma), 3))))
save_tab(t2c, apply(t2c, 1, function(r) do.call(row, as.list(r))), "tab2c_dist_recovery")

# ---------- 3. Time series, main run: dAIC of the 10 models ----------
theo <- c(BA = "1", RA = "4", NG = "0")
t3 <- data.frame(); l3 <- c()
for (key in names(an$fits_main)) {
  f <- an$fits_main[[key]]
  v <- sub("_.*", "", key)
  d <- ifelse(is.na(f$dAIC), "--", ifelse(f$dAIC < 0.5, "\\textbf{0}", formatC(round(f$dAIC), format = "d", big.mark = ",")))
  d <- ifelse(f$flag == "boundary", paste0(d, "$^b$"), d)
  best <- f$model[which.min(f$AIC)]
  t3 <- rbind(t3, data.frame(series = key, t(setNames(round(f$dAIC, 1), f$model)), best = best, check.names = FALSE))
  l3 <- c(l3, do.call(row, as.list(c(lab_of(key), d, best,
                                     if (best %in% c(theo[v], paste0(theo[v], "+"))) "yes" else "no"))))
  if (key %in% c("BA_1000", "RA_1000")) l3 <- c(l3, "\\midrule")
}
save_tab(t3, l3, "tab3_ts_main")

# lag-1 autocorrelation of the residuals of the best model (main run)
ac1 <- sapply(names(an$fits_main), function(key) {
  v <- sub("_.*", "", key); ti <- as.numeric(sub(".*_", "", key)); j <- match(ti, track)
  t <- if (v == "NG") 1000:1e5 else ti:1e5
  y <- switch(v, BA = mr$ba$ts[t, j] * sqrt(ti), RA = mr$ra$ts[t, j] + log(5 + ti - 1) - 1, NG = mr$ng$ts[t, j])
  f <- an$fits_main[[key]]; bm <- f$model[which.min(f$AIC)]
  e <- y - f_model(bm, unlist(f[f$model == bm, c("a", "b", "c")]), t)
  cor(e[-1], e[-length(e)])
})

# ---------- 4. Parameters vs predictions (main run, 50 replicates, exact curve) ----------
get <- function(f, m, col) f[f$model == m, col]
pt <- an$par_ts
l4 <- c(); t4 <- data.frame()
for (j in 1:4) {
  key <- paste0("BA_", track[j]); p <- pt[pt$series == key, ]
  t4 <- rbind(t4, data.frame(series = key, q = c("b (model 2)", "a (model 1)"),
    pred = c(f2(0.5), paste0(f2(an$pred$a_ba_exact[j]), " (MF: 1)")),
    main = c(f2(get(an$fits_main[[key]], "2", "b")), f2(get(an$fits_main[[key]], "1", "a"))),
    reps = c(pm(p$b2_mean, p$b2_sd), pm(p$a1_mean, p$a1_sd)),
    exact = c(f2(get(an$fits_exact[[key]], "2", "b"), 3), f2(get(an$fits_exact[[key]], "1", "a"), 3))))
}
for (j in 1:4) {
  key <- paste0("RA_", track[j]); p <- pt[pt$series == key, ]
  fe <- an$fits_exact[[key]]
  t4 <- rbind(t4, data.frame(series = key, q = c("a (model 4)", "$d_1$ (model 4+)"),
    pred = c(f2(1), "4.50 (guide: 0)"),
    main = c(f2(get(an$fits_main[[key]], "4", "a")), f2(get(an$fits_main[[key]], "4+", "b"))),
    reps = c(pm(p$a4_mean, p$a4_sd), "--"),
    exact = c(f2(get(fe, "4+", "a"), 3), f2(get(fe, "4+", "b"), 3))))
}
for (j in 1:4) {
  key <- paste0("NG_", track[j]); p <- pt[pt$series == key, ]
  t4 <- rbind(t4, data.frame(series = key, q = c("$10^3a$ (model 0+)", "$d$ (model 0+)"),
    pred = c(f2(2), "2.00 (Eq. 7: 0)"),
    main = c(f2(1000 * get(an$fits_main[[key]], "0+", "a")), f2(get(an$fits_main[[key]], "0+", "b"))),
    reps = c(pm(1000 * p$a0p_mean, 1000 * p$a0p_sd), pm(p$d0p_mean, p$d0p_sd, 1)),
    exact = c(f2(1000 * get(an$fits_exact[[key]], "0+", "a"), 3), f2(get(an$fits_exact[[key]], "0+", "b"), 3))))
}
for (i in seq_len(nrow(t4))) {
  l4 <- c(l4, row(if (i %% 2 == 1) lab_of(t4$series[i]) else "", t4$q[i], t4$pred[i], t4$main[i], t4$reps[i], t4$exact[i]))
  if (i %in% c(8, 16)) l4 <- c(l4, "\\midrule")
}
save_tab(t4, l4, "tab4_ts_params")

# ---------- 5. Winners over 50 replicates + selection on mean / exact curve ----------
w <- an$win_ts
t5 <- data.frame(series = w$series, `2+` = w$`2+`, `3+` = w$`3+`, `4+` = w$`4+`,
                 other = rowSums(w[, c("0", "1", "2", "3", "4", "0+", "1+")]),
                 theo2 = round(100 * w$theo_within2), ensemble = an$sel$ensemble,
                 exact = an$sel$exact_minRSS, ac1 = f2(ac1, 3), check.names = FALSE)
l5 <- c()
for (i in seq_len(nrow(t5))) {
  l5 <- c(l5, row(lab_of(t5$series[i]), t5$`2+`[i], t5$`3+`[i], t5$`4+`[i], t5$other[i],
                  paste0(t5$theo2[i], "\\%"), t5$ensemble[i], t5$exact[i], t5$ac1[i]))
  if (i %in% c(4, 8)) l5 <- c(l5, "\\midrule")
}
save_tab(t5, l5, "tab5_ts_reps")

# ---------- 6. Mean-field vs exact vs ensemble mean ----------
e <- an$err[an$err$t %in% c(1e3, 1e5), ]
t6 <- data.frame(series = paste0(e$variant, "_", e$ti), t = ifelse(e$t == 1e3, "$10^3$", "$10^5$"),
                 mf = f2(e$mean_field), exact = f2(e$exact), ens = pm(e$ens_mean, e$ens_sd),
                 relerr = paste0(f2(100 * e$relerr_mf, 1), "\\%"), z = f2(e$z))
l6 <- c(); prev <- ""
for (i in seq_len(nrow(t6))) {
  if (e$variant[i] != prev && prev != "") l6 <- c(l6, "\\midrule")
  prev <- e$variant[i]
  l6 <- c(l6, row(lab_of(t6$series[i]), t6$t[i], t6$mf[i], t6$exact[i], t6$ens[i], t6$relerr[i], t6$z[i]))
}
save_tab(t6, l6, "tab6_error")
z_all <- an$err$z
cat("checks:", length(z_all), " |z|>2:", sum(abs(z_all) > 2), " max|z|:", max(abs(z_all)), "\n")

# ---------- 7. Degree distributions ----------
mods <- an$dd_main$BA$tab$model
t7 <- data.frame(); l7 <- c()
nice <- c(BA = "BA", RA = "RA", NG_1000 = "NG, $t=10^3$", NG_10000 = "NG, $t=10^4$", NG_100000 = "NG, $t=10^5$")
for (k in names(an$dd_main)) {
  tb <- an$dd_main[[k]]$tab
  d <- ifelse(tb$dAICc < 0.5, "\\textbf{0}", formatC(round(tb$dAICc), format = "d", big.mark = ","))
  d <- ifelse(tb$bound, paste0(d, "$^b$"), d)
  w7 <- an$win_dd[an$win_dd$dist == k, mods]
  w6 <- an$win_dd6[an$win_dd6$dist == k, mods[1:6]]
  wins7 <- paste(paste0(names(w7)[w7 > 0], " ", w7[w7 > 0]), collapse = ", ")
  wins6 <- paste(paste0(names(w6)[w6 > 0], " ", w6[w6 > 0]), collapse = ", ")
  t7 <- rbind(t7, data.frame(dist = k, t(setNames(round(tb$dAICc, 1), tb$model)), wins_all = wins7,
                             wins_guide = wins6, check.names = FALSE))
  l7 <- c(l7, do.call(row, as.list(c(nice[k], d, wins6))))
}
save_tab(t7, l7, "tab7_dd")

# parameters of the distributions vs predictions
pd <- an$par_dd
gp <- function(k, p) pd[pd$dist == k & pd$par == p, ]
dr <- an$disp_reps
t8 <- data.frame(
  dist = c("BA", "BA", "RA", "RA", "NG_1000", "NG_10000", "NG_100000"),
  q = c("$\\gamma$ (zeta)", "$\\gamma$ (trunc. zeta)", "$q$ (geometric)", "$c$ (trunc. geom.)",
        "$\\lambda$; var/mean", "$\\lambda$; var/mean", "$\\lambda$; var/mean"),
  pred = c("3 (exact law: 2.30)", "3", "0.632 (exact: 0.500)", "0.693 ($-\\log(1-q)$)", "1", "1", "1"),
  main = c(f2(an$dd_main$BA$par[["gamma"]], 3), f2(an$dd_main$BA$par[["gamma_t"]], 3),
           f2(an$dd_main$RA$par[["q"]], 3), f2(an$dd_main$RA$par[["c_t"]], 3),
           paste0(f2(an$dd_main$NG_1000$par[["lambda"]]), "; ", f2(an$disp_main[1])),
           paste0(f2(an$dd_main$NG_10000$par[["lambda"]]), "; ", f2(an$disp_main[2])),
           paste0(f2(an$dd_main$NG_100000$par[["lambda"]]), "; ", f2(an$disp_main[3]))),
  reps = c(pm(gp("BA", "gamma")$mean, gp("BA", "gamma")$sd, 3), pm(gp("BA", "gamma_t")$mean, gp("BA", "gamma_t")$sd, 3),
           pm(gp("RA", "q")$mean, gp("RA", "q")$sd, 3), pm(gp("RA", "c_t")$mean, gp("RA", "c_t")$sd, 3),
           paste0(f2(gp("NG_1000", "lambda")$mean), "; ", pm(mean(dr[1, ]), sd(dr[1, ]))),
           paste0(f2(gp("NG_10000", "lambda")$mean), "; ", pm(mean(dr[2, ]), sd(dr[2, ]))),
           paste0(f2(gp("NG_100000", "lambda")$mean), "; ", pm(mean(dr[3, ]), sd(dr[3, ])))))
t8$dist <- nice[t8$dist]
save_tab(t8, apply(t8, 1, function(r) do.call(row, as.list(r))), "tab8_dd_params")

# ---------- 9. m0 sweep ----------
ag <- sw$agg; as <- sw$agg_sd
t9 <- data.frame(m0 = ag$m0, ti = ag$ti, b = pm(ag$b2_ba, as$b2_ba), a1 = pm(ag$a1_ba, as$a1_ba),
                 a1_pred = f2(ag$a1_pred), a4 = pm(ag$a4_ra, as$a4_ra),
                 q = ifelse(ag$ti == 1, f2(ag$q_ra, 3), ""), q_exact = ifelse(ag$ti == 1, f2(ag$q_exact, 3), ""),
                 q_guide = ifelse(ag$ti == 1, f2(ag$q_guide, 3), ""))
t9 <- t9[order(t9$m0, t9$ti), ]
save_tab(t9, apply(t9, 1, function(r) do.call(row, as.list(r))), "tab9_m0")
q9 <- unique(ag[, c("m0", "q_ra", "q_guide", "q_exact")])
q9

# ---------- 10. Age vs degree, main run and replicates ----------
sp <- an$spear_reps; sm <- mr$spear
pfmt <- function(p) ifelse(p < 2.2e-16, "$<2.2\\cdot10^{-16}$", f2(p, 2))
t10 <- data.frame(variant = rownames(sm), rho_main = f2(sm[, "rho"], 3), p_main = pfmt(sm[, "p"]),
                  rho_reps = pm(sp$rho_mean, sp$rho_sd, 3), frac = paste0(round(100 * sp$frac_p05), "\\%"))
save_tab(t10, apply(t10, 1, function(r) do.call(row, as.list(r))), "tab10_spearman")

# ---------- 11. Times ----------
t11 <- data.frame(step = c("Main simulation BA / RA / NG (1 core)", "Model selection recovery, 200 fits (8 cores)",
                           "50 replicates x 3 variants, simulation + all fits (8 cores)",
                           "Fits on main run, ensemble mean and exact curves (1 core)", "m0 sweep, 60 runs (8 cores)"),
                  seconds = c(paste(f2(mr$time, 1), collapse = " / "), f2(va$time_rec, 0), f2(rp$time, 0),
                              f2(an$time_fit, 0), f2(sw$time, 0)))
save_tab(t11, apply(t11, 1, function(r) do.call(row, as.list(r))), "tab11_times")
t11

# ---------- 12. Residual spread by blocks of t (main run) ----------
# SD of the residuals in 4 equal blocks of t; ratio last / first block
hetero <- t(sapply(names(an$fits_main), function(key) {
  v <- sub("_.*", "", key); ti <- as.numeric(sub(".*_", "", key)); j <- match(ti, track)
  t <- if (v == "NG") 1000:1e5 else ti:1e5
  y <- switch(v, BA = mr$ba$ts[t, j] * sqrt(ti), RA = mr$ra$ts[t, j] + log(5 + ti - 1) - 1, NG = mr$ng$ts[t, j])
  f <- an$fits_main[[key]]; bm <- f$model[which.min(f$AIC)]
  e <- y - f_model(bm, unlist(f[f$model == bm, c("a", "b", "c")]), t)
  sds <- tapply(e, cut(t, 4), sd)
  c(sds, ratio = sds[[4]] / sds[[1]])
}))
colnames(hetero) <- c("sd_q1", "sd_q2", "sd_q3", "sd_q4", "ratio")
t12 <- data.frame(series = rownames(hetero), round(hetero, 3))
l12 <- apply(t12, 1, function(r) do.call(row, as.list(c(lab_of(r[1]), f2(as.numeric(r[2:5])), f2(as.numeric(r[6]), 2)))))
l12 <- append(l12, "\\midrule", 8); l12 <- append(l12, "\\midrule", 4)
save_tab(t12, l12, "tab12_resid_sd")
t12

# ---------- 13. Akaike weights of the winner ----------
aw <- function(d) { w <- exp(-d / 2); w / sum(w) }
w_ts <- sapply(an$fits_main, function(f) max(aw(f$dAIC[!is.na(f$dAIC)])))
w_dd <- sapply(an$dd_main, function(x) max(aw(x$tab$dAICc)))
aw(an$dd_main$RA$tab$dAICc)
t13 <- data.frame(fit = c(names(w_ts), paste0("dd_", names(w_dd))), w_best = round(c(w_ts, w_dd), 3))
write.csv(t13, "results/tables/tab13_akaike_w.csv", row.names = FALSE)
t13
