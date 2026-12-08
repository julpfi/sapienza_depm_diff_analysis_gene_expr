# network_functions.R - Shared network helpers for notebooks 03-05
#
# Sourced after config.R (uses random_seed and hub_fraction from there)


# ---- General helpers ------------------------------------------------------

# Upper triangle of a symmetric matrix (each unordered pair once)
upper_values <- function(m) m[upper.tri(m)]

# Jaccard index for logical vectors (element-wise) or character/ID sets
jaccard <- function(a, b) {
  if (is.logical(a)) {
    denom <- sum(a | b)
    if (denom == 0) return(0)
    sum(a & b) / denom
  } else {
    denom <- length(union(a, b))
    if (denom == 0) return(0)
    length(intersect(a, b)) / denom
  }
}


# ---- Gene network construction -------------------------------------------

# Binary adjacency from a correlation or Z matrix with zero diagonal (no self-loops)
#   sign = "abs":      a_ij = 1 if |m_ij| >= threshold  (co-expression, full differential network)
#   sign = "positive": a_ij = 1 if  m_ij >= threshold   (gained/strengthened differential links)
#   sign = "negative": a_ij = 1 if  m_ij <= -threshold  (lost/inverted differential links)
build_adjacency <- function(mat, threshold, sign = c("abs", "positive", "negative")) {
  sign <- match.arg(sign)
  adj <- switch(
    sign,
    abs      = abs(mat) >= threshold,
    positive = mat >= threshold,
    negative = mat <= -threshold
  ) * 1
  diag(adj) <- 0
  adj
}

# Undirected, unweighted graph from a thresholded correlation or Z matrix
build_network <- function(mat, threshold, sign = c("abs", "positive", "negative")) {
  igraph::graph_from_adjacency_matrix(
    build_adjacency(mat, threshold, sign = sign),
    mode = "undirected"
  )
}

# Fisher Z-test matrix for the difference between two correlation matrices
# (condition a vs. condition b), with zero diagonal
fisher_z_diff <- function(cor_a, cor_b, n_a, n_b, clip = 0.999999, var_factor = 1) {
  # Clip correlations slightly inside (-1, 1) so Fisher's z stays finite
  r_a <- pmin(pmax(cor_a, -clip), clip)
  r_b <- pmin(pmax(cor_b, -clip), clip)

  z_a     <- 0.5 * log((1 + r_a) / (1 - r_a))
  z_b     <- 0.5 * log((1 + r_b) / (1 - r_b))
  se_diff <- sqrt(var_factor / (n_a - 3) + var_factor / (n_b - 3))

  z_diff <- (z_a - z_b) / se_diff
  diag(z_diff) <- 0
  z_diff
}


# ---- Gene network analysis ------------------------------------------------

# Compact summary used in threshold sweeps
network_summary <- function(g) {
  k    <- igraph::degree(g)
  comp <- igraph::components(g)
  data.frame(
    edges        = igraph::ecount(g),
    density      = round(igraph::edge_density(g), 4),
    mean_degree  = round(mean(k), 2),
    isolated     = sum(k == 0) / igraph::vcount(g),
    components   = sum(comp$csize > 1),
    lcc_fraction = round(max(comp$csize) / igraph::vcount(g), 4)
  )
}

# Global topology overview of a network
network_overview <- function(g) {
  k <- igraph::degree(g)
  data.frame(
    nodes         = igraph::vcount(g),
    edges         = igraph::ecount(g),
    density       = round(igraph::edge_density(g), 4),
    mean_degree   = round(mean(k), 1),
    median_degree = median(k),
    max_degree    = max(k),
    isolated      = round(sum(k == 0) / igraph::vcount(g), 3),
    lcc_fraction  = round(max(igraph::components(g)$csize) / igraph::vcount(g), 3),
    clustering    = round(igraph::transitivity(g, type = "global"), 3),
    path_length   = round(igraph::mean_distance(g), 2)
  )
}

# Empirical degree distribution P(k) = N(k) / N across connected nodes (k > 0);
# adds a `condition` column when a label is given (for faceted plots)
degree_distribution <- function(g, condition = NULL) {
  k <- igraph::degree(g)
  degree_distro <- as.data.frame(table(k[k > 0]))
  colnames(degree_distro) <- c("k", "count")

  degree_distro$k <- as.numeric(as.character(degree_distro$k))
  degree_distro$p <- degree_distro$count / igraph::vcount(g)
  if (!is.null(condition)) degree_distro$condition <- condition
  degree_distro
}

# Scale-free check: log-log linear fit of P(k) and MLE power-law tail fit with KS test
check_scale_free <- function(g) {
  k  <- igraph::degree(g)
  dd <- degree_distribution(g)

  loglog_fit <- lm(log10(p) ~ log10(k), data = dd)
  powerlaw   <- igraph::fit_power_law(k[k > 0], implementation = "plfit", p.value = TRUE)

  data.frame(
    gamma_loglog = round(-unname(coef(loglog_fit)[2]), 2),
    r2_loglog    = round(summary(loglog_fit)$r.squared, 4),
    gamma_mle    = round(powerlaw$alpha, 2),
    k_min        = powerlaw$xmin,
    ks_p_value   = round(powerlaw$KS.p, 4)
  )
}

# Hubs = connected nodes at or above the (1 - fraction) degree quantile (ties kept)
find_hubs <- function(g, fraction = hub_fraction) {
  k      <- igraph::degree(g)
  cutoff <- quantile(k[k > 0], 1 - fraction)
  sort(k[k >= cutoff], decreasing = TRUE)
}

# Global clustering, mean shortest path length, and maximum degree of a network
network_stats <- function(g) {
  c(
    clustering  = igraph::transitivity(g, type = "global"),
    path_length = igraph::mean_distance(g),
    max_degree  = max(igraph::degree(g))
  )
}

# Compare a network against n_random Erdos-Renyi G(n, m) graphs with the same
# node and edge counts (small-world check and justification for hub analysis).
# Uses the RNG: call set.seed() beforehand for reproducible random graphs.
random_comparison <- function(g, n_random = 10) {
  observed        <- network_stats(g)
  random_networks <- replicate(
    n_random,
    network_stats(igraph::sample_gnm(igraph::vcount(g), igraph::ecount(g)))
  )
  random <- rowMeans(random_networks)

  data.frame(
    clustering         = round(observed[["clustering"]], 3),
    clustering_random  = round(random[["clustering"]], 3),
    path_length        = round(observed[["path_length"]], 2),
    path_length_random = round(random[["path_length"]], 2),
    max_degree         = observed[["max_degree"]],
    max_degree_random  = round(random[["max_degree"]], 1)
  )
}


# ---- Community detection ---------------------------------------------------

# Louvain clustering with a fixed seed right before the call, so results are
# reproducible regardless of earlier RNG use. Weighted graphs use E(g)$weight.
# drop_isolated = TRUE clusters only connected nodes (returns the subgraph too).
run_louvain <- function(g, resolution = 1, drop_isolated = FALSE, seed = random_seed) {
  if (drop_isolated) g <- igraph::induced_subgraph(g, igraph::V(g)[igraph::degree(g) > 0])
  weights <- if (igraph::is_weighted(g)) igraph::E(g)$weight else NULL

  set.seed(seed)
  comm <- igraph::cluster_louvain(g, weights = weights, resolution = resolution)
  list(g = g, comm = comm)
}



# ---- Patient similarity networks (PSN) -------------------------------------

# Z-score each gene (row) across patients; constant genes are set to 0
zscore_genes <- function(expr_mat) {
  expr_z <- t(scale(t(expr_mat)))
  expr_z[is.na(expr_z)] <- 0
  expr_z
}

# Expression PSN: z-score each gene across patients, Pearson correlation between
# patients, negative correlations clipped to 0 (non-negative similarity), zero diagonal.
# expr_mat: genes x patients
expression_similarity <- function(expr_mat) {
  r_mat <- stats::cor(zscore_genes(expr_mat), method = "pearson")
  r_mat[is.na(r_mat)] <- 0

  sim <- pmax(r_mat, 0)
  diag(sim) <- 0
  sim
}

# Mutation PSN: pairwise Jaccard similarity of binary mutation profiles
# (0 when neither patient carries a mutation), zero diagonal.
# mut_bin: patients x genes (0/1)
jaccard_similarity <- function(mut_bin) {
  inter_mat <- mut_bin %*% t(mut_bin)
  row_mut_n <- rowSums(mut_bin)
  union_mat <- outer(row_mut_n, row_mut_n, "+") - inter_mat

  sim <- ifelse(union_mat > 0, inter_mat / union_mat, 0)
  diag(sim) <- 0
  dimnames(sim) <- list(rownames(mut_bin), rownames(mut_bin))
  sim
}

# Weighted undirected PSN graph from a similarity matrix
psn_graph <- function(sim) {
  igraph::graph_from_adjacency_matrix(
    adjmatrix = sim,
    mode      = "undirected",
    weighted  = TRUE,
    diag      = FALSE
  )
}

# Full PSN pipeline: similarity matrix -> weighted graph -> Louvain communities
# sim: patients x patients similarity matrix (e.g. from expression_similarity())
build_psn <- function(sim, seed = random_seed) {
  g    <- psn_graph(sim)
  comm <- run_louvain(g, seed = seed)$comm
  list(
    sim        = sim,
    g          = g,
    comm       = comm,
    membership = as.integer(igraph::membership(comm))
  )
}

# Print community count, modularity, and sizes of a PSN
print_psn_summary <- function(psn, label) {
  cat(label, "communities detected:", length(unique(psn$membership)), "\n")
  cat(label, "modularity:", round(igraph::modularity(psn$comm), 4), "\n")
  print(table(Community = psn$membership))
}
