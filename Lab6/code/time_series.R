# Growth of vertex degree over time (Lab 6, sections 2.2, 3.1 and 4.2).
# For every BA variant and every tracked vertex:
#   1. rescale k_i(t) so that, according to theory, all vertices follow the same curve
#   2. plot the rescaled curves together with the theoretical curve
#   3. fit the 10 functions of section 1.2 with nls() and select the best one by AIC
# Input:  ../data/<Variant>_timeseries_<label>.txt  (columns "t k", from simulate.cpp)
# Output: ../figures/<Variant>_timeseries.pdf
#         ../results/time_series_fits.csv  (every model for every vertex)
#         ../results/time_series_best.csv  (best model per vertex)
# Run from the code/ folder.
library(ggplot2)

dir.create("../figures", showWarnings = FALSE)
dir.create("../results", showWarnings = FALSE)

# Parameters used in the simulation: must match simulate.cpp (defaults in main)
variants <- data.frame(
  model = c("BA", "RandomAttachment", "NoGrowth"),
  n0    = c(5, 5, 1000),
  m0    = c(4, 4, 4),
  stringsAsFactors = FALSE
)

# Tracked vertices: arrival time t_i and the label used in the file name.
# NoGrowth: all vertices exist at t = 0, the label is the vertex id instead.
tracked <- list(
  BA               = data.frame(label = c("t1", "t10", "t100", "t1000"), ti = c(1, 10, 100, 1000)),
  RandomAttachment = data.frame(label = c("t1", "t10", "t100", "t1000"), ti = c(1, 10, 100, 1000)),
  NoGrowth         = data.frame(label = c("v1", "v10", "v100", "v999"),  ti = c(0, 0, 0, 0))
)

# ---------------------------------------------------------------------------
# Rescaling and theory
# ---------------------------------------------------------------------------

# Rescaled degree, which theory says is the same for every vertex
#   t, k : time series of one vertex; ti : its arrival time
rescale <- function(variant, t, k, ti, n0, m0) {
  # TODO: return the rescaled degree for each variant
  #   BA               (eq. 1): k'(t)  = sqrt(ti) * k
  #   RandomAttachment (eq. 5): k''(t) = k + m0 * log(n0 + ti - 1) - m0
  #   NoGrowth                : k itself (no rescaling)
  if (variant == "BA") {
    k * sqrt(ti)
  } else if (variant == "RandomAttachment") {
    k + m0 * log(n0 + ti - 1) - m0
  } else if (variant == "NoGrowth") {
    k
  } else {
    stop("Unknown variant: ", variant)
  }
}

# Theoretical curve of the rescaled degree as a function of t
theory <- function(variant, t, n0, m0) {
  # TODO: return the theoretical curve for each variant
  #   BA               (eq. 2): m0 * sqrt(t)
  #   RandomAttachment (eq. 5): m0 * log(m0 + t - 1)
  #   NoGrowth         (eq. 7): 2 * m0 / n0 * t
  if (variant == "BA") {
    m0 * sqrt(t)
  } else if (variant == "RandomAttachment") {
    m0 * log(m0 + t - 1)
  } else if (variant == "NoGrowth") {
    2 * m0 / n0 * t
  } else {
    stop("Unknown variant: ", variant)
  }
}

# Points used for fitting. The guide: only t between t_i and t_max (the files
# already start at t_i); NoGrowth "may have to exclude points for t < n0".
keep_points <- function(variant, t, n0) {
  if (variant == "NoGrowth") t >= n0 else rep(TRUE, length(t))
}

# ---------------------------------------------------------------------------
# Ensemble of models (section 1.2): formula and number of parameters p
# ---------------------------------------------------------------------------
models <- list(
  "0"  = list(formula = y ~ a * t,                    p = 1),
  "1"  = list(formula = y ~ a * sqrt(t),              p = 1),
  "2"  = list(formula = y ~ a * t^b,                  p = 2),
  "3"  = list(formula = y ~ a * exp(c * t),           p = 2),
  "4"  = list(formula = y ~ a * log(t + d1),          p = 2),
  "0+" = list(formula = y ~ a * t + d,                p = 2),
  "1+" = list(formula = y ~ a * sqrt(t) + d,          p = 2),
  "2+" = list(formula = y ~ a * t^b + d,              p = 3),
  "3+" = list(formula = y ~ a * exp(c * t) + d,       p = 3),
  "4+" = list(formula = y ~ a * log(t + d1) + d2,     p = 3)
)

# AIC for a non-linear regression model [Ritz and Streibig, 2008, eq. 7.2]
get_AIC <- function(RSS, n, p) {
  n * log(2 * pi) + n * log(RSS / n) + n + 2 * (p + 1)
}

# Starting values for nls(): bad ones are the main reason nls() fails
start_values <- function(model_name, t, y) {
  # TODO: return a named list with a starting value for every parameter of the
  #   model, e.g. list(a = 1) for model "0" or list(a = 1, b = 0.5) for model "2".
  #   Hints:
  #   - linear in the parameters (0, 1, 0+, 1+): start from lm(), e.g.
  #       coef(lm(y ~ 0 + sqrt(t)))  gives a for model 1
  #   - model 2: log(y) = log(a) + b log(t), so lm(log(y) ~ log(t)) gives log(a), b
  #   - model 3: log(y) = log(a) + c t, so lm(log(y) ~ t) gives log(a), c
  #     (c is tiny because t goes up to 1e5)
  #   - model 4: d1 must keep t + d1 > 0; d1 = 1 is a safe start, then
  #     a = coef(lm(y ~ 0 + log(t + 1)))
  #   - "+" models: the same as the model without +, and d = 0 (or d2 = 0)
  #   - log() needs y > 0 (true here: degrees are >= m0)
  # unname(): coef() returns named numbers, and nls() would otherwise add those
  # names to the parameter names (e.g. "a.sqrt(t)" instead of "a")
  if (model_name == "0") {
    list(a = unname(coef(lm(y ~ 0 + t))))
  } else if (model_name == "1") {
    list(a = unname(coef(lm(y ~ 0 + sqrt(t)))))
  } else if (model_name == "2") {
    coefs <- unname(coef(lm(log(y) ~ log(t))))
    list(a = exp(coefs[1]), b = coefs[2])
  } else if (model_name == "3") {
    coefs <- unname(coef(lm(log(y) ~ t)))
    list(a = exp(coefs[1]), c = coefs[2])
  } else if (model_name == "4") {
    list(a = unname(coef(lm(y ~ 0 + log(t + 1)))), d1 = 1)
  } else if (model_name == "0+") {
    # lm with intercept: coefs[1] = intercept (d), coefs[2] = slope (a)
    coefs <- unname(coef(lm(y ~ t)))
    list(a = coefs[2], d = coefs[1])
  } else if (model_name == "1+") {
    list(a = unname(coef(lm(y ~ 0 + sqrt(t)))), d = 0)
  } else if (model_name == "2+") {
    coefs <- unname(coef(lm(log(y) ~ log(t))))
    list(a = exp(coefs[1]), b = coefs[2], d = 0)
  } else if (model_name == "3+") {
    coefs <- unname(coef(lm(log(y) ~ t)))
    list(a = exp(coefs[1]), c = coefs[2], d = 0)
  } else if (model_name == "4+") {
    list(a = unname(coef(lm(y ~ 0 + log(t + 1)))), d1 = 1, d2 = 0)
  } else {
    stop("Unknown model: ", model_name)
  }
}

# Fits one model; returns NULL instead of stopping the script if nls() fails
fit_model <- function(model_name, t, y) {
  start <- start_values(model_name, t, y)
  if (length(start) == 0) return(NULL)   # TODO in start_values() not done yet

  # Models 4 and 4+ contain log(t + d1), which is undefined for t + d1 <= 0.
  # The default algorithm can step to such a d1 and fail, so for these models we
  # use the "port" algorithm with a lower bound d1 > -min(t) (other parameters free).
  if ("d1" %in% names(start)) {
    lower <- setNames(rep(-Inf, length(start)), names(start))
    lower["d1"] <- -min(t) + 1e-6
    algorithm <- "port"
  } else {
    lower <- -Inf
    algorithm <- "default"
  }

  tryCatch(
    nls(models[[model_name]]$formula, data = data.frame(t = t, y = y), start = start,
        algorithm = algorithm, lower = lower,
        control = nls.control(maxiter = 200)),
    error = function(e) {
      message("  nls failed for model ", model_name, ": ", conditionMessage(e))
      NULL
    }
  )
}

# ---------------------------------------------------------------------------
# Main loop
# ---------------------------------------------------------------------------
all_fits <- data.frame()

for (v in seq_len(nrow(variants))) {
  variant <- variants$model[v]
  n0 <- variants$n0[v]
  m0 <- variants$m0[v]
  cat("\n=====", variant, "=====\n")

  curves <- data.frame()   # rescaled series of all tracked vertices, for the plot

  for (i in seq_len(nrow(tracked[[variant]]))) {
    label <- tracked[[variant]]$label[i]
    ti    <- tracked[[variant]]$ti[i]
    series <- read.table(file.path("..", "data", paste0(variant, "_timeseries_", label, ".txt")),
                         header = TRUE)

    y_all <- rescale(variant, series$t, series$k, ti, n0, m0)
    curves <- rbind(curves, data.frame(t = series$t, y = y_all, vertex = label))

    keep <- keep_points(variant, series$t, n0)
    t <- series$t[keep]
    y <- y_all[keep]
    n <- length(y)

    for (model_name in names(models)) {
      fit <- fit_model(model_name, t, y)
      if (is.null(fit)) {
        all_fits <- rbind(all_fits, data.frame(Variant = variant, Vertex = label, Model = model_name,
                                               RSS = NA, AIC = NA, Params = NA))
        next
      }
      RSS <- sum(residuals(fit)^2)
      p <- models[[model_name]]$p
      params <- paste(names(coef(fit)), signif(coef(fit), 4), sep = " = ", collapse = ", ")
      all_fits <- rbind(all_fits, data.frame(Variant = variant, Vertex = label, Model = model_name,
                                             RSS = RSS, AIC = get_AIC(RSS, n, p), Params = params))
    }
  }

  # Plot: rescaled degree of every tracked vertex + theoretical curve
  t_grid <- sort(unique(curves$t))
  theory_df <- data.frame(t = t_grid, y = theory(variant, t_grid, n0, m0))
  plot_ts <- ggplot(curves, aes(x = t, y = y, colour = vertex)) +
    geom_line(linewidth = 0.5) +
    geom_line(data = theory_df, aes(x = t, y = y), colour = "black", linetype = "dashed",
              inherit.aes = FALSE, na.rm = TRUE) +
    labs(x = "t", y = "Rescaled degree", colour = "Vertex", title = variant)
  ggsave(file.path("..", "figures", paste0(variant, "_timeseries.pdf")), plot_ts, width = 7, height = 4)
  # log-log version: power laws become straight lines (slope 1/2 for BA, 1 for NoGrowth)
  plot_loglog <- plot_ts + scale_x_log10() + scale_y_log10()
  ggsave(file.path("..", "figures", paste0(variant, "_timeseries_loglog.pdf")),
         plot_loglog, width = 7, height = 4)
}

# AIC difference to the best model of each vertex (0 for the best)
all_fits$Delta <- ave(all_fits$AIC, all_fits$Variant, all_fits$Vertex,
                      FUN = function(a) a - min(a, na.rm = TRUE))
write.csv(all_fits, "../results/time_series_fits.csv", row.names = FALSE)

best <- all_fits[!is.na(all_fits$Delta) & all_fits$Delta == 0, c("Variant", "Vertex", "Model", "Params")]
print(best, row.names = FALSE)
write.csv(best, "../results/time_series_best.csv", row.names = FALSE)

# TODO: check the theoretical predictions with the fitted parameters, e.g.
#   - BA: is model 1 (a sqrt(t)) the best, with a close to m0?
#   - RandomAttachment: is model 4 / 4+ the best, with a ~ m0 and d1 ~ m0 - 1?
#   - NoGrowth: is model 0 / 0+ the best, with a ~ 2 m0 / n0?
#   and add a table to the report marking where the best model differs from theory

for (variant in variants$model) {
  cat("\n=====", variant, "=====\n")
  for (i in seq_len(nrow(tracked[[variant]]))) {
    label <- tracked[[variant]]$label[i]
    best_model <- best[best$Variant == variant & best$Vertex == label, ]
    cat("Vertex", label, "best model:", best_model$Model, "with params:", best_model$Params, "\n")
  }
}