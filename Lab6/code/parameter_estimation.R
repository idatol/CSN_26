# Reused from Lab 2
# Fits the ensemble of discrete distributions to the degree sequence at t_max of
# every Barabasi-Albert variant and saves the minus log-likelihoods and parameters.

# Changes w.r.t. Lab 2:
# 1. Model 3 is the zeta distribution with a FIXED exponent gamma = 3 (instead of 2).
# 2. The support of every model starts at kmin (the minimum possible degree, from
#    list.txt) instead of 1: in BA and random attachment every vertex has degree
#    >= m0, so models that put probability on k < m0 would be penalised unfairly.
#    - Poisson and geometric are applied to the displaced degree y = k - kmin + 1
#    - zeta models are normalised over k >= kmin: sum_{k=kmin}^{inf} k^-gamma
#      = zeta(gamma, shift = kmin) (Hurwitz zeta)
#    With kmin = 1 every formula reduces to the Lab 2 one.
require("stats4")
require("VGAM")
library(ggplot2)


# plot of the functions
dir.create("../figures", showWarnings = FALSE)
dir.create("../results", showWarnings = FALSE)

# pmf factories: the fitted parameter is frozen when the function is created
# (all of them have support k = kmin, kmin + 1, ...)
make_poisson_pmf <- function(lambda, kmin) function(k) {
  y <- k - kmin + 1
  exp(y * log(lambda) - lambda - lfactorial(y)) / (1 - exp(-lambda))
}
make_geometric_pmf  <- function(q, kmin)     function(k) (1 - q)^(k - kmin) * q
make_zeta_pmf       <- function(gamma, kmin) function(k) k^(-gamma) / zeta(gamma, shift = kmin)
make_zeta_trunc_pmf <- function(gamma, kmin, kmax) {
  H <- sum((kmin:kmax)^(-gamma))
  function(k) k^(-gamma) / H
}
# log(S) for the Altmann model, S = sum_{k=kmin}^{N} k^-gamma e^(-delta k).
# Computed as log-sum-exp: with large degrees e^(-delta k) underflows to 0 and
# log(S) would become -Inf, so we factor out the largest term first.
log_altmann_S <- function(gamma, delta, kmin, N) {
  k <- kmin:N
  log_terms <- -gamma * log(k) - delta * k
  mx <- max(log_terms)
  mx + log(sum(exp(log_terms - mx)))
}
make_altmann_pmf <- function(gamma, delta, kmin, N){
  logS <- log_altmann_S(gamma, delta, kmin, N) #Same S as in the likelihood
  function(k) exp(-gamma * log(k) - delta * k - logS)
}

# create one plot with all models
# x: observed degrees, fits: named list of pmfs, filename: base name of output files
plot_fits <- function(x, fits, filename, title = "", truncate_y = FALSE, margin = 0.5) {
  N <- length(x)
  p <- table(x) / N
  df <- data.frame(k = as.numeric(names(p)), p = as.numeric(p))

  # Lower y-limit for the zoomed combined plot: a bit below the smallest observed p(k)
  y_min <- min(df$p) * margin

  k_grid <- seq(min(df$k), max(df$k), by = 1)
  df_fit <- do.call(rbind, lapply(names(fits), function(nm) {
    data.frame(k = k_grid, p = fits[[nm]](k_grid), model = nm)
  }))
  df_fit$model <- factor(df_fit$model, levels = names(fits))

  # Fixed color / linetype per model, so they match across all plots
  color  <- setNames(scales::brewer_pal(palette = "Set1")(max(3, length(fits)))[seq_along(fits)],
                    names(fits))
  line_type  <- setNames(rep_len("solid", length(fits)), names(fits))

  # Builds the log-log plots for a given set of fitted lines and saves them
  save_pair <- function(data_fit, file_base, plot_title, legend = TRUE, zoom = FALSE) {
    plot_normal <- ggplot(df, aes(x = k, y = p)) +
      geom_point(colour = "grey30", alpha = 0.7) +
      geom_line(data = data_fit, aes(colour = model, linetype = model), linewidth = 0.8) +
      scale_colour_manual(values = color) +
      scale_linetype_manual(values = line_type) +
      labs(x = "Degree k", y = "p(k)", title = if (identical(plot_title, "")) NULL else plot_title,
           colour = "Model", linetype = "Model")
    if (zoom) plot_normal <- plot_normal + coord_cartesian(ylim = c(y_min, NA))
    if (!legend) plot_normal <- plot_normal + theme(legend.position = "none")
    w <- if (legend) 7 else 6

    plot_loglog <- plot_normal +
      scale_x_log10() + scale_y_log10() +
      labs(x = "Degree k (log scale)", y = "p(k) (log scale)",
           title = paste0(plot_title))
    ggsave(file.path("..", "figures", paste0(file_base, "_loglog.pdf")),
           plot_loglog, width = w, height = 4)

    list(normal = plot_normal, loglog = plot_loglog)
  }

  # 1) all models in one plot (zoomed if truncate_y = TRUE)
  combined <- save_pair(df_fit,
                        paste0(filename, "_all_models", if (truncate_y) "_zoom" else ""),
                        title,
                        zoom = truncate_y)

  # 2) one plot per model, never zoomed
  individual <- lapply(names(fits), function(nm) {
    safe_nm <- gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", nm))
    save_pair(df_fit[df_fit$model == nm, ],
              paste0(filename, "_", safe_nm),
              paste0(title, " - ", nm),
              legend = FALSE)
  })
  names(individual) <- names(fits)

  invisible(list(combined = combined, individual = individual))
}


# Barabasi-Albert variants to process (one degree sequence at t_max per variant)
variants <- read.table("../list.txt", header = TRUE, as.is = c("model", "file"))

results <- data.frame()
params  <- data.frame()


for (l in 1:nrow(variants)) {
  variant <- variants$model[l]
  print(variant)

  degree_sequence <- read.table(file.path("..", variants$file[l]), header = FALSE)
  x <- sort(degree_sequence$V1)

  # Minimum possible degree of this variant (see list.txt): every model has
  # support k >= kmin, so a smaller observed degree means kmin is wrong
  kmin <- variants$kmin[l]
  if (min(x) < kmin) stop("Observed degree ", min(x), " < kmin = ", kmin, " for ", variant)

  N <- length(x)          # number of nodes
  M <- sum(x)             # sum of degrees

  # Displaced degree for Poisson and geometric: y = 1 for k = kmin
  y <- x - kmin + 1
  My <- sum(y)             # sum of displaced degrees
  C <- sum(lfactorial(y))  # sum of log(y_i!)

  fits <- list() # Collects the pmf of every model for this variant



  #Displaced poisson (model 1), applied to y
  # -L = -My log(lambda) + N (lambda + log(1 - e^-lambda)) + C
  minus_log_likelihood_displaced_poisson <- function(lambda){
    -My * log(lambda) + N * (lambda + log(1 - exp(-lambda))) + C }

  mle_poisson <- mle(minus_log_likelihood_displaced_poisson,
                     start = list(lambda = My / N),
                     method = "L-BFGS-B",
                     lower = c(0.0000001))

  lambda_hat <- attributes(summary(mle_poisson))$coef[1]
  cat("Displaced Poisson\n", "lambda =", lambda_hat, "\n", "-log L =", mle_poisson@min, "\n\n")
  fits[["Displaced Poisson"]] <- make_poisson_pmf(lambda_hat, kmin)



  #Displaced geometric (model 2), applied to y
  # -L = -(My - N) log(1 - q) - N log(q)
  minus_log_likelihood_geometric <- function(q){
    -(My - N) * log(1 - q) - N * log(q)
  }

  mle_geometric <- mle(minus_log_likelihood_geometric,
                       start = list(q = N / My),
                       method = "L-BFGS-B",
                       lower = c(0.0000001),
                       upper = c(0.9999999))

  q_hat <- attributes(summary(mle_geometric))$coef[1]
  cat("Displaced Geometric\n", "q =", q_hat, "\n", "-log L =", mle_geometric@min, "\n\n")
  fits[["Displaced Geometric"]] <- make_geometric_pmf(q_hat, kmin)



  # Zeta with gamma = 3 (model 3), support k >= kmin
  # Exponent predicted by the standard Barabasi-Albert model
  # No MLE is necessary because gamma is fixed at 3.
  # We calculate the negative log-likelihood directly.
  minus_log_likelihood_zeta3 <- function() {
    N * log(zeta(3, shift = kmin)) + 3 * sum(log(x)) }

  nll_zeta3 <- minus_log_likelihood_zeta3()
  cat("ZETA gamma = 3\n", "gamma =", 3, "\n", "-log L =", nll_zeta3, "\n\n")
  fits[["Zeta (gamma = 3)"]] <- make_zeta_pmf(3, kmin)


  #Zeta (model 4), support k >= kmin
  minus_log_likelihood_zeta <- function(gamma) {
    N * log(zeta(gamma, shift = kmin)) + gamma * sum(log(x))
  }

  mle_zeta <- mle(minus_log_likelihood_zeta,
                  start = list(gamma = 2),
                  method = "L-BFGS-B",
                  lower = c(1.0000001))
  gamma_hat <- attributes(summary(mle_zeta))$coef[1]

  cat("ZETA gamma = parameter\n", "gamma =", gamma_hat, "\n", "-log L =", mle_zeta@min, "\n\n")
  nll_zeta <- mle_zeta@min
  fits[[paste0("Zeta (gamma = ", round(gamma_hat, 2), ")")]] <- make_zeta_pmf(gamma_hat, kmin)



  #Zeta - right-truncated (model 5), support kmin <= k <= kmax
  #kmax = max degree (MLE of kmax, see Lab 2 report for the derivation)
  kmax <- max(x)

  minus_log_likelihood_zeta_truncated <- function(gamma) {
    H <- sum((kmin:kmax)^(-gamma))
    N * log(H) + gamma * sum(log(x))
  }

  mle_zeta_t <- mle(minus_log_likelihood_zeta_truncated,
                    start = list(gamma = 2),
                    method = "L-BFGS-B",
                    lower = c(1.0000001))
  gamma_hat_t <- attributes(summary(mle_zeta_t))$coef[1]

  cat("ZETA right-truncated\n", "gamma =", gamma_hat_t, "kmax =", kmax, "\n", "-log L =", mle_zeta_t@min, "\n\n")
  nll_zeta_truncated <- mle_zeta_t@min
  fits[[paste0("Right-truncated zeta (gamma = ", round(gamma_hat_t, 2), ")")]] <-
    make_zeta_trunc_pmf(gamma_hat_t, kmin, kmax)

  #Altmann, support kmin <= k <= N
  # -L = N log(S) + gamma M' + delta M, with S = sum_{k=kmin}^{N} k^-gamma e^(-delta k)
  Msum <- sum(log(x))   # M' = sum of log degrees

  minus_log_likelihood_altmann <- function(gamma, delta) {
    N * log_altmann_S(gamma, delta, kmin, N) + gamma * Msum + delta * M
  }

  mle_altmann <- mle(minus_log_likelihood_altmann,
                     start = list(gamma = 1.5, delta = 0.01),
                     method = "L-BFGS-B",
                     lower = c(0.0000001, 0.0000001))

  fits[[paste0("Altmann (gamma = ", round(coef(mle_altmann)[1], 2),
               ", delta = ", round(coef(mle_altmann)[2], 3), ")")]] <-
    make_altmann_pmf(coef(mle_altmann)[1], coef(mle_altmann)[2], kmin, N)

  cat("Altmann\n", "gamma =", coef(mle_altmann)[1], "delta =", coef(mle_altmann)[2], "\n", "-log L =", mle_altmann@min, "\n\n")

  # Plot models for this variant
  plot_fits(x, fits, filename = paste0(variant), title = "", truncate_y = TRUE)



  # Store the minus log-likelihood of each model for this variant
  results <- rbind(results, data.frame(Model = variant, N = N,
                                       Poisson = mle_poisson@min,
                                       Geometric = mle_geometric@min,
                                       Zeta3 = nll_zeta3,
                                       Zeta = nll_zeta,
                                       ZetaT = nll_zeta_truncated,
                                       Altmann = mle_altmann@min))
  # save parameters
  params <- rbind(params, data.frame(
    Model    = variant,
    lambda   = unname(lambda_hat),
    q        = unname(q_hat),
    gamma1   = unname(gamma_hat),
    gamma2   = unname(gamma_hat_t),
    kmin     = kmin,
    kmax     = kmax,
    gamma3   = unname(coef(mle_altmann)[1]),
    delta    = unname(coef(mle_altmann)[2])
  ))
}

# Save once all variants are done
write.csv(results, "../results/minus_log_likelihoods.csv", row.names = FALSE)
write.csv(params, "../results/params.csv", row.names = FALSE)
