library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 10L
G <- matrix(0L, p, p)
prior <- matrix(0.5, p, p)
diag(prior) <- 0
b <- 3L
b_star <- 15L
Ds <- diag(p)
Ts <- as.double(Ds)
qp <- choose(p, 2L)
jump <- 2L

fit_multi <- function(iter, burnin, save, progress = 0L) {
    if (!save) {
        return(.C("ggm_bdmcmc_ma_multi_update", iter, burnin, G = as.integer(G),
                  as.double(prior), Ts, K = as.double(b_star * Ds), p, 1e-8,
                  K_hat = double(p^2), p_links = double(p^2), b, b_star,
                  as.double(Ds), jump, progress, PACKAGE = "BDgraph"))
    }

    retained <- max(1L, iter - burnin)
    .C("ggm_bdmcmc_map_multi_update", iter, burnin, G = as.integer(G),
       as.double(prior), Ts, K = as.double(b_star * Ds), p, 1e-8,
       all_graphs = rep(-1L, retained), all_weights = rep(-1, retained),
       K_hat = double(p^2), sample_graphs = rep(strrep("0", qp + 1L), retained),
       graph_weights = double(retained), size_sample_g = 0L, counter_all_g = 0L,
       b, b_star, as.double(Ds), jump, progress, PACKAGE = "BDgraph")
}

set.seed(257)
before_last_batch <- fit_multi(7L, 0L, save = FALSE)
expected_graph <- paste0(matrix(before_last_batch$G, p, p)[upper.tri(G)], collapse = "")

set.seed(257)
invisible(capture.output(recorded <- fit_multi(8L, 7L, save = TRUE, progress = 10L)))
set.seed(257)
invisible(capture.output(averaged <- fit_multi(8L, 7L, save = FALSE, progress = 10L)))
stopifnot(
    recorded$size_sample_g == 1L, recorded$counter_all_g == 1L,
    identical(recorded$all_graphs, 0L), identical(recorded$sample_graphs, expected_graph),
    is.finite(recorded$all_weights), recorded$all_weights > 0,
    identical(recorded$graph_weights, recorded$all_weights),
    isTRUE(all.equal(recorded$K_hat, before_last_batch$K, tolerance = 1e-12)),
    isTRUE(all.equal(averaged$K_hat, recorded$K_hat, tolerance = 1e-12)),
    identical(averaged$G, recorded$G), identical(averaged$K, recorded$K),
    isTRUE(all.equal(averaged$p_links, as.double(before_last_batch$G), tolerance = 1e-12))
)

set.seed(257)
recorded <- fit_multi(24L, 6L, save = TRUE)
set.seed(257)
averaged <- fit_multi(24L, 6L, save = FALSE)
recorded_graphs <- seq_len(recorded$size_sample_g)
weights <- recorded$graph_weights[recorded_graphs]
links <- vapply(strsplit(recorded$sample_graphs[recorded_graphs], "", fixed = TRUE),
                as.integer, integer(qp))
expected_links <- drop(links %*% weights) / sum(weights)
stopifnot(
    recorded$counter_all_g == 18L,
    all(recorded$all_graphs >= 0L & recorded$all_graphs < recorded$size_sample_g),
    all(is.finite(recorded$all_weights) & recorded$all_weights > 0),
    isTRUE(all.equal(sum(weights), sum(recorded$all_weights), tolerance = 1e-12)),
    all(is.finite(averaged$K_hat)),
    isTRUE(all.equal(averaged$K_hat, recorded$K_hat, tolerance = 1e-12)),
    identical(averaged$G, recorded$G), identical(averaged$K, recorded$K),
    isTRUE(all.equal(matrix(averaged$p_links, p, p)[upper.tri(G)],
                     expected_links, tolerance = 1e-12))
)

for (save in c(FALSE, TRUE)) {
    invalid <- try(fit_multi(8L, 8L, save), silent = TRUE)
    stopifnot(inherits(invalid, "try-error"), grepl("burnin", as.character(invalid), fixed = TRUE))
}

if (!is.na(detect_cores())) {
    fit_public <- function(burnin, save) {
        bdgraph(matrix(0, b_star - b, p), method = "ggm", algorithm = "bdmcmc",
                jump = jump, iter = 8L, burnin = burnin, g.prior = prior, save = save,
                cores = 1L, verbose = FALSE)
    }
    set.seed(257)
    recorded <- fit_public(7L, save = TRUE)
    set.seed(257)
    averaged <- fit_public(7L, save = FALSE)
    stopifnot(length(recorded$sample_graphs) == 1L, identical(recorded$all_graphs, 1),
              is.finite(recorded$all_weights), recorded$all_weights > 0,
              identical(recorded$all_weights, recorded$graph_weights),
              all(is.finite(recorded$K_hat)), identical(recorded$K_hat, averaged$K_hat),
              identical(plinks(recorded), plinks(averaged)),
              inherits(try(fit_public(8L, save = TRUE), silent = TRUE), "try-error"))
}
