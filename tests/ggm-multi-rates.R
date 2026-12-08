library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 10L
b <- 3L
jump <- 2L
empty <- matrix(0L, p, p)

fit_multi_rates <- function(Ds, K, G, prior, n, iter, save) {
    Ts <- as.double(chol(solve(Ds)))
    b_star <- b + n
    if (!save) {
        return(.C("ggm_bdmcmc_ma_multi_update", iter, 0L, G = as.integer(G),
                  as.double(prior), Ts, K = as.double(K), p, 1e-8, K_hat = double(p^2),
                  p_links = double(p^2), b, b_star, as.double(Ds), jump, 0L,
                  PACKAGE = "BDgraph"))
    }

    graph_buffer <- rep(strrep("0", choose(p, 2L) + 1L), iter)
    .C("ggm_bdmcmc_map_multi_update_scaled", iter, 0L, G = as.integer(G),
       as.double(prior), Ts, K = as.double(K), p, 1e-8, all_graphs = integer(iter),
       all_weights = double(iter), K_hat = double(p^2), sample_graphs = graph_buffer,
       graph_weights = double(iter), size_sample_g = 0L, counter_all_g = 0L,
       b, b_star, as.double(Ds), jump, 0L, log_weight_scale = double(1L),
       log_all_weights = double(iter), PACKAGE = "BDgraph")
}

rate_on_diagonal_precision <- function(Ds, K, G, prior, i, j) {
    # The conditional Normal log factor has no contribution from other entries
    # of the precision column when the input precision is diagonal.
    standardized <- (Ds[i, j] / sqrt(Ds[j, j])) * sqrt(K[i, i])
    log_factor <- (standardized^2 + log(2 * pi) - log(Ds[j, j]) + log(K[i, i])) / 2
    d <- sum(G[, i] * G[, j])
    log_constant <- log(2 * sqrt(pi)) + lgamma((b + d + 1) / 2) - lgamma((b + d) / 2)
    log_birth <- qlogis(prior[i, j]) + log_factor - log_constant
    min(0, if (G[i, j] == 1L) -log_birth else log_birth)
}

# Squaring this scale's off-diagonal directly overflows, even though the
# correct waiting weight is within the double range.
Ds <- diag(1e200, p)
Ds[1L, 2L] <- Ds[2L, 1L] <- 1e199
K <- diag(4e-200, p)
prior <- empty
prior[1L, 2L] <- prior[2L, 1L] <- 0.5
log_wait <- -rate_on_diagonal_precision(Ds, K, empty, prior, 1L, 2L)
set.seed(24)
recorded <- fit_multi_rates(Ds, K, empty, prior, 1L, 1L, TRUE)
stopifnot(is.finite(recorded$all_weights), recorded$all_weights > 0,
          abs(log(recorded$all_weights) - log_wait) < 1e-10,
          identical(recorded$all_weights, recorded$graph_weights),
          recorded$log_weight_scale == 0,
          abs(recorded$log_all_weights - log_wait) < 1e-10,
          identical(recorded$G[1L + p], 1L))

# Both death rates round to zero on their original scale. On the shifted
# scale only the second candidate has positive weight.
n <- 1000000L
Ds <- diag(n, p)
Ds[1L, 2L] <- Ds[2L, 1L] <- 0.55 * n
Ds[3L, 4L] <- Ds[4L, 3L] <- 0.50 * n
K <- diag(p)
G <- 1L - diag(1L, p)
prior <- G
prior[1L, 2L] <- prior[2L, 1L] <- prior[3L, 4L] <- prior[4L, 3L] <- 0.5
log_rates <- c(rate_on_diagonal_precision(Ds, K, G, prior, 1L, 2L),
               rate_on_diagonal_precision(Ds, K, G, prior, 3L, 4L))
stopifnot(all(exp(log_rates) == 0), identical(exp(log_rates - max(log_rates)), c(0, 1)))
log_wait <- -max(log_rates)
first_graph <- G
first_graph[3L, 4L] <- first_graph[4L, 3L] <- 0
set.seed(24)
first <- fit_multi_rates(Ds, K, G, prior, n, 1L, FALSE)
stopifnot(all(first$G == first_graph))

set.seed(24)
recorded <- fit_multi_rates(Ds, K, G, prior, n, 2L, TRUE)
set.seed(24)
averaged <- fit_multi_rates(Ds, K, G, prior, n, 2L, FALSE)
stopifnot(identical(recorded$G, averaged$G), identical(recorded$K, averaged$K),
          identical(recorded$K_hat, averaged$K_hat), all(is.finite(recorded$K_hat)),
          isTRUE(all.equal(recorded$K_hat, as.double(K), tolerance = 1e-12)),
          isTRUE(all.equal(averaged$p_links, as.double(G), tolerance = 1e-12)),
          recorded$counter_all_g == 2L, recorded$size_sample_g == 2L,
          all(is.finite(recorded$all_weights)), all(is.finite(recorded$graph_weights)),
          identical(recorded$all_weights, c(1, 0)),
          abs(recorded$log_weight_scale - log_wait) < 1e-8,
          abs(recorded$log_all_weights[1L] - log_wait) < 1e-8,
          all(is.finite(recorded$log_all_weights)))

if (!is.na(detect_cores())) {
    warm <- structure(list(last_graph = G, last_K = K), class = "bdgraph")
    set.seed(24)
    saved_fit <- bdgraph(Ds - diag(p), n = n, g.start = warm, g.prior = prior,
                         iter = 2L, burnin = 0L, jump = jump, save = TRUE,
                         cores = 1L, verbose = FALSE)
    set.seed(24)
    mean_fit <- bdgraph(Ds - diag(p), n = n, g.start = warm, g.prior = prior,
                        iter = 2L, burnin = 0L, jump = jump, save = FALSE,
                        cores = 1L, verbose = FALSE)
    stopifnot(identical(saved_fit$K_hat, mean_fit$K_hat),
              identical(plinks(saved_fit), plinks(mean_fit)),
              all(plinks(saved_fit, burnin = 1L)[upper.tri(G)] == first_graph[upper.tri(G)]),
              all(is.finite(saved_fit$all_weights)), all(is.finite(saved_fit$graph_weights)),
              length(saved_fit$log_weight_scale) == 1L,
              length(saved_fit$log_all_weights) == 2L,
              abs(saved_fit$log_weight_scale - log_wait) < 1e-8,
              all(is.finite(saved_fit$log_all_weights)))
}

# The very unlikely second edge makes the batch exhaust its duplicate draws.
batch_observations <- matrix(0, 4L, 3L)
batch_prior <- matrix(0, 3L, 3L)
batch_prior[1L, 2L] <- batch_prior[2L, 1L] <- 0.9
batch_prior[1L, 3L] <- batch_prior[3L, 1L] <- 1e-12

fit_with_batch_size <- function(jump, save) {
    set.seed(17L)
    invisible(capture.output(fit <- bdgraph(
        batch_observations, g.prior = batch_prior, iter = 1L, burnin = 0L,
        jump = jump, save = save, cores = 1L, verbose = FALSE
    )))
    list(fit = fit, seed = .Random.seed)
}

for (save in c(FALSE, TRUE)) {
    capped <- fit_with_batch_size(2L, save)
    oversized <- fit_with_batch_size(10L, save)
    stopifnot(identical(capped$seed, oversized$seed),
              identical(capped$fit, oversized$fit))
}
