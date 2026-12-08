library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 10L
b <- 3L
n <- 12L
b_star <- b + n
iter <- 5L
jump <- 2L
Ds <- diag(p)
Ts <- as.double(Ds)
empty <- matrix(0L, p, p)
path <- 1L * (abs(row(empty) - col(empty)) == 1L)

fit_fixed_native <- function(G, burnin, save) {
    if (!save) {
        return(.C("ggm_bdmcmc_ma_multi_update", iter, burnin, G = as.integer(G),
                  as.double(G), Ts, K = as.double(Ds), p, 1e-8, K_hat = double(p^2),
                  p_links = double(p^2), b, b_star, as.double(Ds), jump, 1000L,
                  PACKAGE = "BDgraph"))
    }

    retained <- iter - burnin
    graph_buffer <- strrep("0", choose(p, 2L) + 1L)
    .C("ggm_bdmcmc_map_multi_update", iter, burnin, G = as.integer(G),
       as.double(G), Ts, K = as.double(Ds), p, 1e-8, all_graphs = integer(retained),
       all_weights = double(retained), K_hat = double(p^2),
       sample_graphs = rep(graph_buffer, retained), graph_weights = double(retained),
       size_sample_g = 0L, counter_all_g = 0L, b, b_star, as.double(Ds), jump, 1000L,
       PACKAGE = "BDgraph")
}

for (G in list(empty, path)) {
    set.seed(45)
    precision_draws <- rgwish(n = iter, adj = G, b = b_star, D = Ds)
    expected_seed <- .Random.seed
    expected_graph <- paste0(G[upper.tri(G)], collapse = "")
    for (burnin in c(iter - 1L, iter - 3L)) {
        set.seed(45)
        averaged <- fit_fixed_native(G, burnin, save = FALSE)
        stopifnot(identical(.Random.seed, expected_seed))
        set.seed(45)
        recorded <- fit_fixed_native(G, burnin, save = TRUE)
        retained <- iter - burnin
        expected_mean <- apply(precision_draws[, , seq.int(burnin + 1L, iter), drop = FALSE],
                               1:2, mean)
        expected_links <- G[upper.tri(G)]
        stopifnot(identical(.Random.seed, expected_seed),
                  identical(recorded$K, averaged$K), identical(recorded$K_hat, averaged$K_hat),
                  all(recorded$G == G), all(averaged$G == G),
                  isTRUE(all.equal(matrix(recorded$K, p, p), precision_draws[, , iter])),
                  isTRUE(all.equal(matrix(recorded$K_hat, p, p), expected_mean)),
                  all(matrix(averaged$p_links, p, p)[upper.tri(G)] == expected_links),
                  recorded$size_sample_g == 1L, recorded$counter_all_g == retained,
                  recorded$sample_graphs[1L] == expected_graph,
                  identical(recorded$all_graphs, integer(retained)),
                  identical(recorded$all_weights, rep(1, retained)),
                  recorded$graph_weights[1L] == retained)
    }
}

if (!is.na(detect_cores())) {
    graph_only_start <- structure(list(last_graph = empty), class = "bdgraph")
    fit_fixed <- function(G, save) {
        set.seed(54)
        bdgraph(matrix(0, n, p), method = "ggm", algorithm = "bdmcmc", jump = jump,
                iter = iter, burnin = iter - 1L, g.prior = G, g.start = graph_only_start,
                save = save, cores = 1L, verbose = FALSE)
    }
    for (G in list(empty, path)) {
        set.seed(54)
        precision_draws <- rgwish(n = iter, adj = G, b = b_star, D = Ds)
        averaged <- fit_fixed(G, save = FALSE)
        recorded <- fit_fixed(G, save = TRUE)
        stopifnot(all(recorded$last_graph == G), all(averaged$last_graph == G),
                  identical(recorded$K_hat, averaged$K_hat),
                  identical(recorded$last_K, averaged$last_K),
                  isTRUE(all.equal(recorded$K_hat, precision_draws[, , iter],
                                   check.attributes = FALSE)),
                  identical(plinks(recorded), plinks(averaged)),
                  all(plinks(recorded)[upper.tri(G)] == G[upper.tri(G)]),
                  length(recorded$all_graphs) == 1L, recorded$all_graphs == 1L,
                  identical(recorded$all_weights, 1), identical(recorded$graph_weights, 1))
    }
}
