
library(igraph)
library(Matrix)

N <- 1000

# six networks of size N; ER, BA and WS have mean degree ~6
build_networks <- function(n = N, seed = 1) {
  set.seed(seed)
  list(
    ER       = sample_gnp(n, 6 / (n - 1)),
    BA       = sample_pa(n, m = 3, directed = FALSE),
    WS       = sample_smallworld(1, n, nei = 3, p = 0.05),
    Complete = make_full_graph(n),
    Tree     = make_tree(n, children = 2, mode = "undirected"),
    Star     = make_star(n, mode = "undirected")
  )
}

lambda1 <- function(g) eigen_centrality(g)$value

# basic description of each network
describe_networks <- function(nets) {
  data.frame(
    network    = names(nets),
    edges      = sapply(nets, ecount),
    mean_deg   = sapply(nets, function(g) mean(degree(g))),
    max_deg    = sapply(nets, function(g) max(degree(g))),
    components = sapply(nets, function(g) components(g)$no),
    lambda1    = sapply(nets, lambda1),
    row.names  = NULL
  )
}


# discrete-time SIS with synchronous updates: the new state only uses states at t-1.
# a node is infected at t if
# - it was infected and did not recover (prob 1 - gamma), or
# - at least one infected neighbour infected it (each tries with prob beta).
# so a node that recovers can be reinfected in the same step, as in Chakrabarti et al.
# A: sparse adjacency matrix. Returns the fraction infected at t = 0..tmax.
sim_sis <- function(A, beta, gamma, p0, tmax) {
  n <- nrow(A)
  x <- logical(n)
  x[sample.int(n, max(1, round(p0 * n)))] <- TRUE
  frac <- numeric(tmax + 1)
  frac[1] <- mean(x)
  for (t in 1:tmax) {
    m <- as.vector(A %*% as.numeric(x)) # infected neighbours of each node
    infected_by_nb <- runif(n) < 1 - (1 - beta)^m
    stays <- x & (runif(n) > gamma)
    x <- stays | infected_by_nb
    frac[t + 1] <- mean(x)
    if (!any(x)) break  # absorbing state: rest stays 0
  }
  frac
}

# R independent runs; returns a (tmax+1) x R matrix
sim_many <- function(A, beta, gamma, p0, tmax, R) {
  sapply(seq_len(R), function(r) sim_sis(A, beta, gamma, p0, tmax))
}


net_cols <- c(ER = "#ef476f", BA = "#39103e", WS = "#2c4f33",
              Complete = "#06d6a0", Tree = "#118ab2", Star = "#ffd100")
