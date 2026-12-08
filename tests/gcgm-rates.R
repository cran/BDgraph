library(BDgraph)

p <- 3L
nodes <- seq_len(p)
upper <- upper.tri(diag(p))
edge_nodes <- which(upper, arr.ind = TRUE)
graphs <- as.matrix(expand.grid(0:1, 0:1, 0:1))
graph_names <- apply(graphs, 1L, paste0, collapse = "")

# On a clique of size k, the G-Wishart normalizer is the Wishart integral
# with shape + k - 1 degrees of freedom and inverse scale D.
log_clique_normalizer <- function(members, shape, D) {
    k <- length(members)
    df <- shape + k - 1L
    log_det <- as.numeric(determinant(D[members, members, drop = FALSE])$modulus)
    df * (k * log(2) - log_det) / 2 + k * (k - 1L) * log(pi) / 4 +
        sum(lgamma((df + 1L - seq_len(k)) / 2))
}

# Every three-node graph is decomposable. In a forest, each edge and each
# isolated vertex is a clique. A vertex shared by two edges is a separator.
log_graph_normalizer <- function(edges, shape, D) {
    if (all(edges == 1L)) return(log_clique_normalizer(nodes, shape, D))

    cliques <- edge_nodes[edges == 1L, , drop = FALSE]
    endpoints <- as.vector(cliques)
    isolates <- setdiff(nodes, endpoints)
    separators <- endpoints[duplicated(endpoints)]
    log_edges <- apply(cliques, 1L, log_clique_normalizer, shape = shape, D = D)
    log_isolates <- vapply(isolates, log_clique_normalizer, 0.0, shape = shape, D = D)
    log_separators <- vapply(separators, log_clique_normalizer, 0.0, shape = shape, D = D)
    sum(log_edges) + sum(log_isolates) - sum(log_separators)
}

exact_continuous_posterior <- function(x, prior, shape) {
    n <- nrow(x)
    scores <- scale(qnorm(apply(x, 2L, rank) / (n + 1L)))
    D <- diag(p)
    Ds <- D + crossprod(scores)
    log_marginal <- apply(graphs, 1L, function(edges) {
        log_graph_normalizer(edges, shape + n, Ds) - log_graph_normalizer(edges, shape, D)
    })
    prior_mass <- apply(graphs, 1L, function(edges) prod(ifelse(edges == 1L, prior, 1 - prior)))
    posterior_mass <- prior_mass * exp(log_marginal - max(log_marginal))
    posterior_mass / sum(posterior_mass)
}

check_posterior <- function(x, prior, shape, not_cont, expected, seed) {
    iter <- 240000L
    burnin <- 5000L
    prior_matrix <- matrix(0, p, p)
    prior_matrix[upper] <- prior
    prior_matrix <- prior_matrix + t(prior_matrix)
    fit <- function(save) {
        set.seed(seed)
        bdgraph(x, method = "gcgm", algorithm = "bdmcmc", jump = 1L, iter = iter,
                burnin = burnin, g.prior = prior_matrix, df.prior = shape,
                not.cont = not_cont, save = save, cores = 1L, verbose = FALSE)
    }

    averaged <- fit(FALSE)
    seed_after_averaging <- .Random.seed
    saved <- fit(TRUE)
    expected_links <- drop(crossprod(graphs, expected))
    sampled_graphs <- match(saved$sample_graphs, graph_names)
    stopifnot(!anyNA(sampled_graphs), !anyDuplicated(sampled_graphs),
              all(abs(plinks(averaged, round = Inf)[upper] - expected_links) < 0.007),
              identical(.Random.seed, seed_after_averaging),
              identical(averaged$last_graph, saved$last_graph),
              identical(averaged$last_K, saved$last_K),
              isTRUE(all.equal(averaged$K_hat, saved$K_hat)),
              isTRUE(all.equal(plinks(averaged, round = Inf), plinks(saved, round = Inf))))

    trace <- saved$all_graphs
    weights <- saved$all_weights
    movable <- sum(prior > 0 & prior < 1)
    stopifnot(length(trace) == iter - burnin, length(weights) == length(trace),
              all(is.finite(weights) & weights >= 1 / (1 + movable) & weights <= 1))

    sums_by_graph <- vapply(seq_along(sampled_graphs), function(i) sum(weights[trace == i]), 0.0)
    stopifnot(isTRUE(all.equal(sums_by_graph, saved$graph_weights)))
    sampled_probabilities <- numeric(nrow(graphs))
    sampled_probabilities[sampled_graphs] <- sums_by_graph / sum(weights)
    stopifnot(all(abs(sampled_probabilities - expected) < 0.007))

    last_graph <- match(paste0(saved$last_graph[upper], collapse = ""), graph_names)
    states <- graphs[c(sampled_graphs[trace], last_graph), , drop = FALSE]
    flips <- rowSums(abs(states[-1L, , drop = FALSE] - states[-nrow(states), , drop = FALSE]))
    stopifnot(all(flips <= 1L), any(flips == 0L), any(flips == 1L))
}

# All observations are distinct within each column. Fixing the normal scores
# reduces the benchmark to a Gaussian likelihood with scatter crossprod(scores).
x <- cbind(seq_len(12L), c(1, 2, 6, 4, 9, 5, 3, 11, 10, 7, 12, 8),
           c(7, 1, 2, 10, 5, 11, 8, 3, 12, 6, 4, 9))
one_edge_prior <- c(0.1, 0, 0)
all_edges_prior <- c(0.1, 0.25, 0.45)
for (prior in list(one_edge_prior, all_edges_prior)) {
    expected <- exact_continuous_posterior(x, prior, shape = 4L)
    check_posterior(x, prior, shape = 4L, not_cont = rep(0, p), expected, seed = 57L)
}

# The constant discrete endpoints impose no rank constraints. The third
# variable is isolated, so its rank likelihood cancels from the graph odds.
x <- cbind(rep(0, 4L), rep(1, 4L), c(1, 2, 1, 0))
prior <- c(0.2, 0, 0)
expected <- ifelse(graph_names == "000", 0.8, ifelse(graph_names == "100", 0.2, 0))
check_posterior(x, prior, shape = 3L, not_cont = rep(1, p), expected, seed = 93L)
