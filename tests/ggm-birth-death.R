library(BDgraph)

# Exercise both native entry points even when CPU detection is unavailable.
invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 3L
n <- 4L
b <- 4L
b_star <- b + n
empty <- matrix(0, p, p)
one_edge <- empty
one_edge[2L, 3L] <- one_edge[3L, 2L] <- 1

sample_ggm <- function(prior, iter, burnin, save, Ds = diag(p), G = empty,
                       K = diag(b_star / diag(Ds))) {
    Ts <- as.double(chol(solve(Ds)))
    if (!save) {
        return(.C("ggm_bdmcmc_ma", iter, burnin, G = as.integer(G), as.double(prior),
                  Ts, K = as.double(K), p, 1e-8, K_hat = double(p^2),
                  p_links = double(p^2), b, b_star, as.double(Ds), 0L,
                  PACKAGE = "BDgraph"))
    }

    retained <- iter - burnin
    graph_buffer <- strrep("0", p * (p - 1L) / 2L + 1L)
    fit <- .C("ggm_bdmcmc_map", iter, burnin, G = as.integer(G), as.double(prior),
              Ts, K = as.double(K), p, 1e-8,
              all_graphs = integer(retained), all_weights = double(retained),
              K_hat = double(p^2), sample_graphs = rep(graph_buffer, retained),
              graph_weights = double(retained), size_sample_g = 0L,
              b, b_star, as.double(Ds), 0L, PACKAGE = "BDgraph")
    indices <- seq_len(fit$size_sample_g)
    fit$sample_graphs <- fit$sample_graphs[indices]
    fit$graph_weights <- fit$graph_weights[indices]
    fit$all_graphs <- fit$all_graphs + 1L
    fit
}

# The only optional edge is (2,3). Its clique contribution relative to the
# two singleton components follows from their G-Wishart normalizing constants.
expected_link <- function(prior, Ds) {
    log_clique_ratio <- function(shape, D) {
        log(2 * sqrt(pi)) + lgamma((shape + 1) / 2) - lgamma(shape / 2) +
            (shape * sum(log(diag(D))) - (shape + 1) * log(det(D))) / 2
    }
    plogis(qlogis(prior) + log_clique_ratio(b_star, Ds[2:3, 2:3]) -
               log_clique_ratio(b, diag(2L)))
}

iter <- 120000L
burnin <- 1000L
prior <- 0.2 * one_edge
set.seed(130)
averaged <- sample_ggm(prior, iter, burnin, save = FALSE)
seed_after_averaging <- .Random.seed
set.seed(130)
recorded <- sample_ggm(prior, iter, burnin, save = TRUE)

trace <- recorded$all_graphs
weights <- recorded$all_weights
graphs <- recorded$sample_graphs
stopifnot(identical(.Random.seed, seed_after_averaging),
          identical(averaged$G, recorded$G), identical(averaged$K, recorded$K),
          isTRUE(all.equal(averaged$K_hat, recorded$K_hat)),
          identical(sort(graphs), c("000", "001")),
          length(trace) == iter - burnin, length(weights) == length(trace),
          any(diff(trace) == 0L),
          all(is.finite(weights) & weights >= 0.5 & weights <= 1))
trace_totals <- vapply(seq_along(graphs), function(i) sum(weights[trace == i]), 0.0)
stopifnot(isTRUE(all.equal(trace_totals, recorded$graph_weights)))

probability <- matrix(averaged$p_links, p, p)[2L, 3L]
exact <- expected_link(0.2, diag(p))
stopifnot(abs(probability - exact) < 0.008,
          isTRUE(all.equal(probability, sum(trace_totals[graphs == "001"]) / sum(weights))),
          all(abs(diag(matrix(averaged$K_hat, p, p)) - (b_star + c(0, exact, exact))) < 0.12))

# A correlated case where the old full-redraw chain heavily favored the edge.
Ds <- diag(c(2, 10, 10))
Ds[2L, 3L] <- Ds[3L, 2L] <- 10 * sqrt(0.6)
set.seed(121)
correlated <- sample_ggm(0.05 * one_edge, iter, burnin, save = FALSE, Ds = Ds)
stopifnot(abs(matrix(correlated$p_links, p, p)[2L, 3L] - expected_link(0.05, Ds)) < 0.025)

# The death rate of the starting edge underflows. The refresh still supplies
# one event and a finite waiting weight per iteration.
Ds <- diag(c(101, 1001, 1001))
Ds[2L, 3L] <- Ds[3L, 2L] <- 999.9
set.seed(11)
concentrated <- sample_ggm(prior, 25L, 0L, save = TRUE, Ds = Ds,
                           G = one_edge, K = b_star * solve(Ds))
stopifnot(length(concentrated$all_weights) == 25L, concentrated$all_weights[1L] == 1,
          all(is.finite(concentrated$all_weights) & concentrated$all_weights > 0),
          all(is.finite(concentrated$K_hat)), all(is.finite(concentrated$K)))

# A fully fixed graph records unit weights and still refreshes the precision.
Ds <- diag(c(2, 3, 4))
set.seed(23)
fixed <- sample_ggm(empty, 30L, 10L, save = TRUE, Ds = Ds)
stopifnot(identical(fixed$sample_graphs, "000"),
          identical(fixed$all_graphs, rep(1L, 20L)),
          identical(fixed$all_weights, rep(1, 20L)), fixed$graph_weights == 20,
          all(fixed$G == 0L), all(is.finite(fixed$K_hat)),
          identical(matrix(fixed$K, p, p), diag(diag(matrix(fixed$K, p, p)))))

# A sweep on the empty graph draws independent Gamma diagonals with shape
# b_star / 2 and rates Ds[j,j] / 2.
set.seed(27)
diagonals <- replicate(4000L, {
    fit <- sample_ggm(empty, 1L, 0L, save = FALSE, Ds = Ds)
    diag(matrix(fit$K, p, p))
})
stopifnot(all(abs(rowMeans(diagonals) / (b_star / diag(Ds)) - 1) < 0.05),
          all(abs(apply(diagonals, 1L, var) / (2 * b_star / diag(Ds)^2) - 1) < 0.12),
          all(abs(cor(t(diagonals))[upper.tri(Ds)]) < 0.05))

if (!is.na(detect_cores())) {
    run <- function(save) {
        set.seed(41)
        bdgraph(matrix(0, n, p), method = "ggm", jump = 1, iter = 500L,
                burnin = 100L, df.prior = b, g.prior = prior, cores = 1,
                verbose = FALSE, save = save)
    }
    averaged <- run(FALSE)
    recorded <- run(TRUE)
    stopifnot(length(recorded$all_graphs) == 400L,
              isTRUE(all.equal(averaged$K_hat, recorded$K_hat)),
              isTRUE(all.equal(plinks(averaged, round = 12), plinks(recorded, round = 12))))

    # The Gaussian default stays at one above the automatic multi-edge cutoff.
    default_data <- matrix(0, 22L, 20L)
    default_prior <- matrix(0, 20L, 20L)
    default_prior[1:3, 1:3] <- 0.5
    run_default <- function(save, ...) {
        set.seed(41)
        bdgraph(default_data, method = "ggm", algorithm = "bdmcmc", iter = 300L,
                burnin = 60L, g.prior = default_prior, cores = 1, verbose = FALSE,
                save = save, ...)
    }
    for (save in c(FALSE, TRUE)) {
        implicit <- run_default(save)
        explicit <- run_default(save, jump = 1L)
        stopifnot(identical(implicit, explicit))
        if (save) stopifnot(length(implicit$all_graphs) == 240L)
    }

    # Restricting an equicorrelated precision to a path makes it indefinite.
    full <- matrix(1, p, p) - diag(p)
    path <- full
    path[1L, 3L] <- path[3L, 1L] <- 0
    warm <- structure(list(last_graph = full, last_K = diag(p) + 0.9 * full),
                      class = "bdgraph")
    progress <- capture.output(restarted <- bdgraph(
        matrix(0, n, p), method = "ggm", jump = 1, iter = 1L, burnin = 0L,
        g.prior = path, g.start = warm, cores = 1, verbose = TRUE, save = TRUE
    ))
    stopifnot(all(restarted$last_graph == path), restarted$K_hat[1L, 3L] == 0,
              all(diag(chol(restarted$K_hat)) > 0), any(grepl("done", progress, fixed = TRUE)))

    error <- try(bdgraph(matrix(0, n, p), method = "ggm", jump = 1,
                         iter = 1L, burnin = 1L, save = TRUE), silent = TRUE)
    stopifnot(inherits(error, "try-error"))

    # The fixed empty graph draws Gamma diagonals even when the diagonal
    # scatter has such different scales that solve(D + S) rejects it.
    shape <- 3.9
    posterior_shape <- shape + n
    scatter <- diag(c(1e18, 2, 3))
    rates <- (diag(scatter) + 1) / 2
    set.seed(53)
    expected_diagonal <- rgamma(p, shape = posterior_shape / 2, rate = rates)

    # One eligible edge, zero scatter. Seed 1 selects the birth, so the
    # recorded waiting weight and new precision exercise both shapes.
    edge <- empty
    edge[1L, 2L] <- edge[2L, 1L] <- 1
    edge_prior <- 0.35
    birth_rate <- exp(qlogis(edge_prior) + 0.5 * log(posterior_shape / 2) +
                      lgamma(shape / 2) - lgamma((shape + 1) / 2))
    set.seed(1)
    stopifnot(birth_rate < 1, runif(1) < birth_rate / (1 + birth_rate))
    coefficient <- rnorm(1, sd = sqrt(posterior_shape))
    expected_birth <- diag(posterior_shape, p)
    expected_birth[1L, 2L] <- expected_birth[2L, 1L] <- coefficient
    expected_birth[2L, 2L] <- rgamma(1, posterior_shape / 2, rate = 0.5) +
        coefficient^2 / posterior_shape

    for (save in c(FALSE, TRUE)) {
        set.seed(53)
        ill_conditioned <- bdgraph(scatter, n = n, method = "ggm", jump = 1,
                                    df.prior = shape, iter = 1L, burnin = 0L,
                                    g.prior = empty, cores = 1, verbose = FALSE, save = save)
        stopifnot(all(abs(diag(ill_conditioned$last_K) / expected_diagonal - 1) < 1e-12))

        set.seed(1)
        fractional <- bdgraph(matrix(0, n, p), method = "ggm", jump = 1,
                               df.prior = shape, iter = 1L, burnin = 0L,
                               g.prior = edge_prior * edge, cores = 1, verbose = FALSE, save = save)
        stopifnot(all(fractional$last_graph == edge),
                  isTRUE(all.equal(fractional$last_K, expected_birth, tolerance = 1e-12)))
        if (save) stopifnot(abs(fractional$all_weights - 1 / (1 + birth_rate)) < 1e-12)
    }
}
