library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 4L
b <- 3L
b_star <- 7L
i <- 1L
j <- 2L
Ds <- diag(c(1.4, 1.7, 2, 1.6))
Ds[i, j] <- Ds[j, i] <- 0.4
buffer <- strrep("0", p * (p - 1L) / 2L + 1L)

# The candidate closes a four-cycle in the zero-common-neighbor case.
base <- matrix(0L, p, p)
base[1L, 3L] <- base[3L, 4L] <- base[2L, 4L] <- 1L
base <- base + t(base)

for (d in 0:2) {
    if (d >= 1L) base[1L, 4L] <- base[4L, 1L] <- 1L
    if (d == 2L) base[2L, 3L] <- base[3L, 2L] <- 1L
    stopifnot(sum(base[, i] * base[, j]) == d)

    # Published approximation to I_(G + e)(b, I) / I_(G - e)(b, I).
    log_constant_ratio <- log(2 * sqrt(pi)) + lgamma((b + d + 1) / 2) -
        lgamma((b + d) / 2)
    for (direction in c(1, -1)) {
        G <- base
        G[i, j] <- G[j, i] <- as.integer(direction == -1)
        prior <- G
        prior[i, j] <- prior[j, i] <- if (direction == 1) 0.12 else 0.82
        K <- diag(b_star, p) + G / 4

        Q <- solve(K[-j, -j])
        z <- K[-j, j]
        z[i] <- 0
        precision <- Ds[j, j] * Q[i, i]
        linear <- Ds[i, j] + Ds[j, j] * sum(Q[i, ] * z)
        log_factor <- (log(2 * pi / precision) + linear^2 / precision) / 2
        log_rate <- direction * (qlogis(prior[i, j]) + log_factor - log_constant_ratio)
        stopifnot(log_rate < 0)

        fit <- .C("ggm_bdmcmc_map", 1L, 0L, as.integer(G), as.double(prior),
                  as.double(chol(solve(Ds))), as.double(K), p, 1e-8,
                  all_graphs = integer(1L), all_weights = double(1L),
                  K_hat = double(p^2), sample_graphs = buffer,
                  graph_weights = double(1L), size_sample_g = 0L, b, b_star,
                  as.double(Ds), 0L, PACKAGE = "BDgraph")
        expected_weight <- 1 / (1 + exp(log_rate))
        stopifnot(abs(fit$all_weights - expected_weight) < 1e-12)
    }
}
