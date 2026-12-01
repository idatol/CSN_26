# Reused from Lab 2 (model_selection.R).
# Reads the minus log-likelihoods from parameter_estimation.R and computes AIC and BIC,
# their differences (Delta) and weights for each distribution and BA variant.
# Change w.r.t. Lab 2: model 3 is the zeta distribution with gamma = 3 (Zeta3).
# Run from the code/ folder.

# AIC with a correction for sample size: m2logL is -2 log L
get_AIC <- function(m2logL, K, N) {
  m2logL + 2 * K * N / (N - K - 1)
}

get_BIC <- function(m2logL, K, N) {
  m2logL + K * log(N)
}

# K = number of free parameters of every model (column name -> K)
all_models <- c(Poisson = 1, Geometric = 1, Zeta3 = 0, Zeta = 1, ZetaT = 2, Altmann = 2)

# Adds <crit>_<model>, Delta_<model>, Weight_<model> columns for crit in AIC/BIC
# (same column names as in Lab 2: Delta_BIC_* and Weight_BIC_* for BIC)
model_selection <- function(mll, models) {
  for (crit in c("AIC", "BIC")) {
    f <- if (crit == "AIC") get_AIC else get_BIC
    tag <- if (crit == "AIC") "" else "BIC_"
    # the file stores -log L, so multiply by 2
    for (m in names(models)) mll[[paste0(crit, "_", m)]] <- f(2 * mll[[m]], models[[m]], mll$N)
    vals <- as.matrix(mll[paste0(crit, "_", names(models))])
    best <- apply(vals, 1, min)
    # Difference to the best model (0 for the best) and weights exp(-Delta/2) / sum
    e <- exp(-(vals - best) / 2)
    e_total <- rowSums(e)
    for (i in seq_along(models)) {
      m <- names(models)[i]
      mll[[paste0("Delta_", tag, m)]] <- vals[, i] - best
      mll[[paste0("Weight_", tag, m)]] <- e[, i] / e_total
    }
    mll[[paste0("Best_", crit)]] <- names(models)[apply(vals, 1, which.min)]
  }
  mll
}

mll <- read.table("../results/minus_log_likelihoods.csv", header = TRUE, sep = ",")

res <- model_selection(mll, all_models)
print(res)
write.csv(res, "../results/model_selection.csv", row.names = FALSE)

##### Rerun without the Altmann model (additional model, as in Lab 2)
res_noalt <- model_selection(mll[setdiff(names(mll), "Altmann")],
                             all_models[names(all_models) != "Altmann"])
print(res_noalt)
write.csv(res_noalt, "../results/model_selection_without_altmann.csv", row.names = FALSE)
