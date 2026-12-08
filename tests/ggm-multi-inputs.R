library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

p <- 10L
n <- 12L
b <- 3.9
b_star <- b + n
Ds <- diag(p)
empty <- matrix(0L, p, p)
with_edge <- empty
with_edge[1L, 2L] <- with_edge[2L, 1L] <- 1L
prior <- 0.05 * with_edge
jump <- 2L

run_native <- function(graph_prior, save) {
    Ts <- as.double(Ds)
    if (!save) {
        return(.C("ggm_bdmcmc_ma_multi_update_real", 1L, 0L, G = as.integer(empty),
                  as.double(graph_prior), Ts, K = as.double(Ds), p, 1e-8, K_hat = double(p^2),
                  p_links = double(p^2), b, b_star, as.double(Ds), jump, 0L,
                  PACKAGE = "BDgraph"))
    }

    .C("ggm_bdmcmc_map_multi_update_scaled_real", 1L, 0L, G = as.integer(empty),
       as.double(graph_prior), Ts, K = as.double(Ds), p, 1e-8,
       all_graphs = integer(1L), all_weights = double(1L), K_hat = double(p^2),
       sample_graphs = strrep("0", choose(p, 2L) + 1L), graph_weights = double(1L),
       size_sample_g = 0L, counter_all_g = 0L, b, b_star, as.double(Ds), jump, 0L,
       log_weight_scale = double(1L), log_all_weights = double(1L), PACKAGE = "BDgraph")
}

# From an empty graph with identity Ds and diagonal K, the only edge has
# a Gamma-ratio birth rate with no shared-neighbor or off-diagonal terms.
log_wait <- function(K) {
    log_birth <- qlogis(prior[1L, 2L]) + log(K[1L, 1L] / 2) / 2 +
        lgamma(b / 2) - lgamma((b + 1) / 2)
    -min(0, log_birth)
}

set.seed(257)
invisible(runif(1L))
expected <- rgwish(adj = with_edge, b = b_star, D = Ds)
expected_seed <- .Random.seed
for (save in c(FALSE, TRUE)) {
    set.seed(257)
    fit <- run_native(prior, save)
    stopifnot(identical(.Random.seed, expected_seed), all(fit$G == with_edge),
              isTRUE(all.equal(matrix(fit$K, p, p), expected, tolerance = 1e-12)))
    if (save) stopifnot(abs(log(fit$all_weights) - log_wait(Ds)) < 1e-12)
}

set.seed(257)
expected <- rgwish(adj = empty, b = b_star, D = Ds)
expected_seed <- .Random.seed
for (save in c(FALSE, TRUE)) {
    set.seed(257)
    fit <- run_native(empty, save)
    stopifnot(identical(.Random.seed, expected_seed), all(fit$G == empty),
              isTRUE(all.equal(matrix(fit$K_hat, p, p), expected, tolerance = 1e-12)))
    if (save) stopifnot(identical(fit$all_weights, 1))
}

for (invalid_jump in list(2.75, 0L, Inf, NA_real_, c(2L, 3L), .Machine$integer.max + 1)) {
    invalid <- tryCatch(bdgraph(empty, n = n, method = "ggm", algorithm = "bdmcmc",
                                iter = 1L, burnin = 0L, jump = invalid_jump,
                                cores = 1L, verbose = FALSE), error = conditionMessage)
    stopifnot(is.character(invalid), grepl("'jump'", invalid, fixed = TRUE))
}

if (!is.na(detect_cores())) {
    run_public <- function(S, graph_prior, save) {
        bdgraph(S, n = n, method = "ggm", algorithm = "bdmcmc", g.prior = graph_prior,
                iter = 1L, burnin = 0L, jump = jump, df.prior = b, save = save,
                cores = 1L, verbose = FALSE)
    }

    set.seed(257)
    initial <- rgwish(adj = empty, b = b_star, D = Ds)
    invisible(runif(1L))
    expected <- rgwish(adj = with_edge, b = b_star, D = Ds)
    expected_seed <- .Random.seed
    for (save in c(FALSE, TRUE)) {
        set.seed(257)
        fit <- run_public(empty, prior, save)
        stopifnot(identical(.Random.seed, expected_seed), all(fit$last_graph == with_edge),
                  isTRUE(all.equal(unname(fit$K_hat), initial, tolerance = 1e-12)),
                  isTRUE(all.equal(fit$last_K, expected, tolerance = 1e-12)))
        if (save) stopifnot(abs(log(fit$all_weights) - log_wait(initial)) < 1e-12)
    }

    # Use a positive-definite scale whose condition number exceeds the solve() limit.
    scatter <- diag(c(1e18, rep(0, p - 1L)))
    movable <- empty
    movable[2L, 3L] <- movable[3L, 2L] <- 0.5
    set.seed(46)
    averaged <- run_public(scatter, movable, save = FALSE)
    set.seed(46)
    recorded <- run_public(scatter, movable, save = TRUE)
    stopifnot(all(is.finite(averaged$K_hat)), all(is.finite(averaged$last_K)),
              recorded$last_graph[2L, 3L] == 1L,
              identical(averaged$K_hat, recorded$K_hat),
              identical(averaged$last_K, recorded$last_K),
              identical(plinks(averaged), plinks(recorded)))
}
