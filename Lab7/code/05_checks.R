# extra checks for the report: correctness of the code on cases with a known
# answer, the deterministic theory, and robustness of the Task 2 result.
source("01_functions.R")
library(parallel)
nets <- readRDS("../results/networks.rds")
gamma <- 0.2
cores <- max(1, min(4, detectCores()))
adj <- function(g) as_adjacency_matrix(g, sparse = TRUE)

## 1. validation -------------------------------------------------------------
set.seed(101)
val <- list()
add <- function(check, got, expected)
  val[[length(val) + 1]] <<- data.frame(check, got, expected)
add("lambda1 star = sqrt(n-1)", lambda1(nets$Star), sqrt(N - 1))
add("lambda1 complete = n-1", lambda1(nets$Complete), N - 1)
for (nm in names(nets))
  add(paste("lambda1 by eigen():", nm), lambda1(nets[[nm]]),
      max(eigen(as.matrix(adj(nets[[nm]])), symmetric = TRUE,
                only.values = TRUE)$values))
# beta = 0: pure recovery, infected fraction p0 (1-gamma)^t
f <- rowMeans(sim_many(adj(nets$ER), 0, gamma, 1, 10, 200))
add("beta = 0: fraction at t = 5", f[6], (1 - gamma)^5)
add("beta = 0: fraction at t = 10", f[11], (1 - gamma)^10)
# beta = gamma = 1, two linked nodes, one infected: with parallel updates the
# infection swaps sides for ever; sequential updates would give 0 or 1
f <- sim_sis(adj(make_full_graph(2)), 1, 1, 0.5, 50)
add("parallel update: min fraction", min(f), 0.5)
add("parallel update: max fraction", max(f), 0.5)
# one step on the complete graph, m = 50 infected
b <- 0.02; m <- 50
f <- rowMeans(sim_many(adj(nets$Complete), b, gamma, m / N, 1, 200))
q <- 1 - (1 - b)^m; qi <- 1 - gamma * (1 - b)^(m - 1)
add("complete graph: fraction after one step", f[2], ((N - m) * q + m * qi) / N)
val <- do.call(rbind, val)
print(val, digits = 5)
write.csv(val, "../results/checks_validation.csv", row.names = FALSE)

## 2. theory: iterate the equations of Chakrabarti et al. to the fixed point ---
nlds <- function(A, beta, gamma, tol = 1e-10, itmax = 20000) {
  p <- rep(1, nrow(A))
  for (i in 1:itmax) {
    z <- exp(as.vector(A %*% log1p(-beta * p)))   # prob. of no infection
    q <- 1 - (1 - p + gamma * p) * z
    if (max(abs(q - p)) < tol) break
    p <- q
  }
  mean(q)
}
sweep <- read.csv("../results/sweep_summary.csv")
sweep$theory <- unlist(mclapply(seq_len(nrow(sweep)), function(i)
  nlds(adj(nets[[sweep$network[i]]]), sweep$beta[i], gamma),
  mc.cores = cores, mc.preschedule = FALSE))
write.csv(sweep, "../results/checks_theory.csv", row.names = FALSE)
print(sweep[sweep$s %in% c(0.8, 1.2, 1.5, 2, 3), ], digits = 3)
# effective number of vertices in the leading eigenvector
loc <- data.frame(network = names(nets), n_eff = sapply(nets, function(g) {
  v <- eigen(as.matrix(adj(g)), symmetric = TRUE)$vectors[, 1]
  1 / sum(v^4) }), row.names = NULL)
print(loc); write.csv(loc, "../results/checks_localisation.csv", row.names = FALSE)

## 3. robustness ---------------------------------------------------------------
job <- function(label, g, name, s, p0, tmax, R, seed, beta = NULL) {
  l1 <- lambda1(g)
  if (is.null(beta)) beta <- s * gamma / l1
  set.seed(seed)
  r <- sim_many(adj(g), beta, gamma, p0, tmax, R)
  data.frame(label, network = name, n = vcount(g), seed, lambda1 = l1,
             s = l1 * beta / gamma, p0, tmax, R,
             alive = sum(r[tmax + 1, ] > 0),
             final_frac = mean(r[(tmax - 99):(tmax + 1), ]))
}
jobs <- list()
for (nm in names(nets))                     # start with everybody infected
  jobs[[length(jobs) + 1]] <- list("all infected", nets[[nm]], nm, 1.2, 1, 1000, 20, 201)
big <- local({        # ten times larger networks
  n <- 10000; set.seed(1)
  list(ER = sample_gnp(n, 6 / (n - 1)), BA = sample_pa(n, m = 3, directed = FALSE),
       WS = sample_smallworld(1, n, nei = 3, p = 0.05),
       Tree = make_tree(n, 2, mode = "undirected"), Star = make_star(n, mode = "undirected"))
})
for (nm in names(big))
  jobs[[length(jobs) + 1]] <- list("n = 10000", big[[nm]], nm, 1.2, 0.1, 1000, 20, 202)
for (sd in 2:11) {                          # other random networks
  set.seed(sd)
  o <- list(ER = sample_gnp(N, 6 / (N - 1)), BA = sample_pa(N, m = 3, directed = FALSE),
            WS = sample_smallworld(1, N, nei = 3, p = 0.05))
  for (nm in names(o)) for (s in c(0.8, 1.2))
    jobs[[length(jobs) + 1]] <- list("other networks", o[[nm]], nm, s, 0.1, 1000, 10, sd)
}
for (nm in c("BA", "Star"))                 # Task 1 setting, ten times longer
  jobs[[length(jobs) + 1]] <- list("Task 1, long", nets[[nm]], nm, NA, 0.05, 2000, 20, 203, 0.02)
rob <- do.call(rbind, mclapply(jobs, function(j) do.call(job, j),
                               mc.cores = cores, mc.preschedule = FALSE))
write.csv(rob, "../results/checks_robustness.csv", row.names = FALSE)
print(rob[rob$label != "other networks", ], digits = 3)
o <- rob[rob$label == "other networks", ]
print(aggregate(cbind(alive, R) ~ network + s, o, sum))
print(aggregate(lambda1 ~ network, o, range), digits = 4)
