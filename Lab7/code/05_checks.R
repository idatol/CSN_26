# extra checks:
# validation of the code on cases with a known answer
# robustness of the Task 2 result just above and below the threshold
# Task 1 repeated with other random numbers on BA and the star
# clustering and localisation of the leading eigenvector of each network.

source("01_functions.R")
library(parallel)
nets <- readRDS("../results/networks.rds")
gamma <- 0.2
ncores <- max(1, min(4, detectCores()))
adj <- function(g) as_adjacency_matrix(g, sparse = TRUE)

# validation
set.seed(101)
val <- list()
add <- function(check, got, expected)
  val[[length(val) + 1]] <<- data.frame(check, got, expected)
add("lambda1 star = sqrt(n-1)", lambda1(nets$Star), sqrt(N - 1))
add("lambda1 complete = n-1", lambda1(nets$Complete), N - 1)

for (name in names(nets))
  add(paste("lambda1 by eigen():", name), lambda1(nets[[name]]), max(eigen(as.matrix(adj(nets[[name]])), symmetric = TRUE, only.values = TRUE)$values))

# beta = 0
frac <- rowMeans(sim_many(adj(nets$ER), 0, gamma, 1, 10, 200))
add("beta = 0: fraction at t = 5", frac[6], (1 - gamma)^5)
add("beta = 0: fraction at t = 10", frac[11], (1 - gamma)^10)

# beta = gamma = 1
frac <- sim_sis(adj(make_full_graph(2)), 1, 1, 0.5, 50)
add("parallel update: min fraction", min(frac), 0.5)
add("parallel update: max fraction", max(frac), 0.5)

beta <- 0.02
n_infected <- 50
frac <- rowMeans(sim_many(adj(nets$Complete), beta, gamma, n_infected / N, 1, 200))
p_new_infection <- 1 - (1 - beta)^n_infected
p_still_infected <- 1 - gamma * (1 - beta)^(n_infected - 1)
add("complete graph: fraction after one step", frac[2], ((N - n_infected) * p_new_infection + n_infected * p_still_infected) / N)
val <- do.call(rbind, val)
print(val, digits = 5)
write.csv(val, "../results/checks_validation.csv", row.names = FALSE)

# network statistics
# n_eff = 1 / sum(lead_vector^4)
loc <- data.frame(network = names(nets), n_eff = sapply(nets, function(g) {
  lead_vector <- eigen(as.matrix(adj(g)), symmetric = TRUE)$vectors[, 1]
  1 / sum(lead_vector^4) }), clustering = sapply(nets, transitivity), row.names = NULL)
print(loc, digits = 3)
write.csv(loc, "../results/checks_localisation.csv", row.names = FALSE)
cat("ER component sizes:", sort(components(nets$ER)$csize), "\n")

# robustness, one block of n_runs runs
job <- function(label, g, name, beta, p0, tmax, n_runs, seed) {
  set.seed(seed)
  runs <- sim_many(adj(g), beta, gamma, p0, tmax, n_runs)
  data.frame(label, network = name, n = vcount(g), seed, lambda1 = lambda1(g), s = lambda1(g) * beta / gamma, 
            p0, tmax, R = n_runs, alive_1000 = sum(runs[1001, ] > 0), alive_end = sum(runs[tmax + 1, ] > 0))
}

jobs <- list()
put <- function(...) jobs[[length(jobs) + 1]] <<- list(...)
beta_for_s <- function(g, s) s * gamma / lambda1(g)

n <- 10000
set.seed(1)
big_nets <- list(ER = sample_gnp(n, 6 / (n - 1)), BA = sample_pa(n, m = 3, directed = FALSE),
            WS = sample_smallworld(1, n, nei = 3, p = 0.05),
            Tree = make_tree(n, 2, mode = "undirected"),
            Star = make_star(n, mode = "undirected"))
# 4 blocks of 5 runs
for (name in names(big_nets)) for (block in 1:4)
  put("n = 10000", big_nets[[name]], name, beta_for_s(big_nets[[name]], 1.2), 0.1, 5000, 5, 300 + block)

# start with everybody infected
for (name in names(nets))
  put("all infected", nets[[name]], name, beta_for_s(nets[[name]], 1.2), 1, 5000, 20, 201)

# Task 1, other random numbers
for (name in c("BA", "Star")) for (block in 1:2)
  put("Task 1 repeated", nets[[name]], name, 0.02, 0.05, 3000, 20, 400 + block)

# other random networks
for (net_seed in 2:11) {
  set.seed(net_seed)
  other_nets <- list(ER = sample_gnp(N, 6 / (N - 1)), BA = sample_pa(N, m = 3, directed = FALSE),
            WS = sample_smallworld(1, N, nei = 3, p = 0.05))

  for (name in names(other_nets)) for (s in c(0.8, 1.2))
    put("other networks", other_nets[[name]], name, beta_for_s(other_nets[[name]], s), 0.1, 5000, 10, net_seed)
}

robustness <- do.call(rbind, mclapply(jobs, function(j) do.call(job, j), mc.cores = ncores, mc.preschedule = FALSE))
write.csv(robustness, "../results/checks_robustness.csv", row.names = FALSE)
robustness$s <- round(robustness$s, 2)
print(aggregate(cbind(R, alive_1000, alive_end) ~ network + s + tmax + label, robustness, sum))
