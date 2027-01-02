
library(igraph)
library(Matrix)

N <- 1000

# six networks of size N. ER, BA and WS have mean degree ~6
build_networks <- function(n = N, seed = 1) {
  set.seed(seed)
  list(
    ER = sample_gnp(n, 6 / (n - 1)),
    BA = sample_pa(n, m = 3, directed = FALSE),
    WS = sample_smallworld(1, n, nei = 3, p = 0.05),
    Complete = make_full_graph(n),
    Tree = make_tree(n, children = 2, mode = "undirected"),
    Star = make_star(n, mode = "undirected")
  )
}

lambda1 <- function(g) eigen_centrality(g)$value

# basic description of each network
describe_networks <- function(nets) {
  data.frame(
    network = names(nets),
    edges = sapply(nets, ecount),
    mean_deg = sapply(nets, function(g) mean(degree(g))),
    max_deg = sapply(nets, function(g) max(degree(g))),
    components = sapply(nets, function(g) components(g)$no),
    lambda1 = sapply(nets, lambda1),
    row.names = NULL
  )
}


# discrete-time SIS with synchronous updates
# the new state only uses states at t-1
# a node is infected at t if:
# - it was infected and did not recover (probability 1 - gamma), or
# - at least one infected neighbour infected it (probability beta each)
# returns the fraction infected at t = 0..tmax
sim_sis <- function(adj_matrix, beta, gamma, p0, tmax) {
  n <- nrow(adj_matrix)
  infected <- logical(n)
  infected[sample.int(n, max(1, round(p0 * n)))] <- TRUE
  frac <- numeric(tmax + 1)
  frac[1] <- mean(infected)
  for (step in 1:tmax) {
    n_infected_nb <- as.vector(adj_matrix %*% as.numeric(infected))
    infected_by_nb <- runif(n) < 1 - (1 - beta)^n_infected_nb
    stays <- infected & (runif(n) > gamma)
    infected <- stays | infected_by_nb
    frac[step + 1] <- mean(infected)
    if (!any(infected)) break # rest stays 0
  }
  frac
}

# n_runs independent runs
# returns a (tmax+1) x n_runs matrix
sim_many <- function(adj_matrix, beta, gamma, p0, tmax, n_runs) {
  sapply(seq_len(n_runs), function(run) sim_sis(adj_matrix, beta, gamma, p0, tmax))
}

net_cols <- c(ER = "#ef476f", BA = "#8338ec", WS = "#fb8500", Complete = "#06d6a0", Tree = "#118ab2", Star = "#ffd100")
