# extra checks: (1) validation of the code on cases with a known answer,
# (2) robustness of the Task 2 result just above (and below) the threshold,
# (3) Task 1 repeated with other random numbers on BA and the star,
# (4) clustering and localisation of the leading eigenvector of each network.
# needs results/networks.rds from 02_task1.R; takes about 2 minutes on 4 cores
source("01_functions.R")
library(parallel)
nets <- readRDS("../results/networks.rds")
gamma <- 0.2
ncores <- max(1, min(4, detectCores()))
adj <- function(g) as_adjacency_matrix(g, sparse = TRUE)

## 1. validation -------------------------------------------------------------
set.seed(101)
val <- list()
add <- function(check, got, expected)
  val[[length(val) + 1]] <<- data.frame(check, got, expected)
add("lambda1 star = sqrt(n-1)", lambda1(nets$Star), sqrt(N - 1))
add("lambda1 complete = n-1", lambda1(nets$Complete), N - 1)
for (nm in names(nets))   # eigen() on the full matrix, independent of igraph
  add(paste("lambda1 by eigen():", nm), lambda1(nets[[nm]]),
      max(eigen(as.matrix(adj(nets[[nm]])), symmetric = TRUE,
                only.values = TRUE)$values))
# beta = 0: pure recovery, the infected fraction is (1-gamma)^t
f <- rowMeans(sim_many(adj(nets$ER), 0, gamma, 1, 10, 200))
add("beta = 0: fraction at t = 5", f[6], (1 - gamma)^5)
add("beta = 0: fraction at t = 10", f[11], (1 - gamma)^10)
# beta = gamma = 1, two linked nodes, one infected: with parallel updates the
# infection swaps sides at every step; sequential updates would give 0 or 1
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

## 4. network statistics -------------------------------------------------------
# n_eff = 1 / sum(v^4): effective number of nodes in the leading eigenvector v
# (close to n if spread out, small if concentrated on a few hubs)
loc <- data.frame(network = names(nets), n_eff = sapply(nets, function(g) {
  v <- eigen(as.matrix(adj(g)), symmetric = TRUE)$vectors[, 1]
  1 / sum(v^4) }), clustering = sapply(nets, transitivity), row.names = NULL)
print(loc, digits = 3)
write.csv(loc, "../results/checks_localisation.csv", row.names = FALSE)
cat("ER component sizes:", sort(components(nets$ER)$csize), "\n")

## 2 and 3. robustness ---------------------------------------------------------
# one block of R runs; alive_1000 and alive_end are numbers of runs
job <- function(label, g, name, beta, p0, tmax, R, seed) {
  set.seed(seed)
  r <- sim_many(adj(g), beta, gamma, p0, tmax, R)
  data.frame(label, network = name, n = vcount(g), seed, lambda1 = lambda1(g),
             s = lambda1(g) * beta / gamma, p0, tmax, R,
             alive_1000 = sum(r[1001, ] > 0), alive_end = sum(r[tmax + 1, ] > 0))
}
jobs <- list()
put <- function(...) jobs[[length(jobs) + 1]] <<- list(...)
bs <- function(g, s) s * gamma / lambda1(g)

n <- 10000; set.seed(1)                     # ten times larger networks
big <- list(ER = sample_gnp(n, 6 / (n - 1)), BA = sample_pa(n, m = 3, directed = FALSE),
            WS = sample_smallworld(1, n, nei = 3, p = 0.05),
            Tree = make_tree(n, 2, mode = "undirected"),
            Star = make_star(n, mode = "undirected"))
for (nm in names(big)) for (k in 1:4)       # 4 blocks of 5 runs
  put("n = 10000", big[[nm]], nm, bs(big[[nm]], 1.2), 0.1, 5000, 5, 300 + k)
for (nm in names(nets))                     # start with everybody infected
  put("all infected", nets[[nm]], nm, bs(nets[[nm]], 1.2), 1, 5000, 20, 201)
for (nm in c("BA", "Star")) for (k in 1:2)  # Task 1, other random numbers
  put("Task 1 repeated", nets[[nm]], nm, 0.02, 0.05, 3000, 20, 400 + k)
for (sd in 2:11) {                          # other random networks
  set.seed(sd)
  o <- list(ER = sample_gnp(N, 6 / (N - 1)), BA = sample_pa(N, m = 3, directed = FALSE),
            WS = sample_smallworld(1, N, nei = 3, p = 0.05))
  for (nm in names(o)) for (s in c(0.8, 1.2))
    put("other networks", o[[nm]], nm, bs(o[[nm]], s), 0.1, 5000, 10, sd)
}
rob <- do.call(rbind, mclapply(jobs, function(j) do.call(job, j),
                               mc.cores = ncores, mc.preschedule = FALSE))
write.csv(rob, "../results/checks_robustness.csv", row.names = FALSE)
rob$s <- round(rob$s, 2)
print(aggregate(cbind(R, alive_1000, alive_end) ~ network + s + tmax + label, rob, sum))
