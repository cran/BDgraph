library(BDgraph)

# Call the two samplers directly so the test can set one OpenMP thread without
# depending on CPU detection, which may be unavailable in a sandbox.
invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

n <- 4L
p <- 3L
b <- 4L
b_star <- b + n
edge_prior <- 0.2
g_prior <- matrix(0, p, p)
g_prior[1L, 2L] <- g_prior[2L, 1L] <- edge_prior

x <- double(n * p)
D <- as.double(diag(p))
G <- integer(p * p)
K <- b_star * D
mu <- double(p)
tu <- rep(1, n)

sample_averaged <- function(g_prior, iter, burnin) {
    .C("tgm_bdmcmc_ma", iter, burnin, G, as.double(g_prior), K, p, 1e-8,
       K_hat = double(p * p), p_links = double(p * p),
       b, b_star, 100L, D, x, n, 1, mu, tu, PACKAGE = "BDgraph")
}

sample_recorded <- function(g_prior, iter, burnin) {
    p <- nrow(g_prior)
    D <- as.double(diag(p))
    saved <- iter - burnin
    graph_buffer <- strrep("0", p * (p - 1L) / 2L + 1L)
    .C("tgm_bdmcmc_map", iter, burnin, integer(p * p), as.double(g_prior),
       D, b_star * D, p, 1e-8,
       all_graphs = integer(saved), all_weights = double(saved),
       K_hat = double(p * p), sample_graphs = rep(graph_buffer, saved),
       graph_weights = double(saved), size_sample_g = 0L,
       b, b_star, D, D, 100L, double(n * p), n, 1, double(p), tu,
       PACKAGE = "BDgraph")
}

iter <- 75000L
burnin <- 101L
saved <- iter - burnin
set.seed(130)
averaged <- sample_averaged(g_prior, iter, burnin)
set.seed(130)
recorded <- sample_recorded(g_prior, iter, burnin)

# Zero data leave the scale matrix at I and increase the G-Wishart shape
# from b to b + n. The two-vertex clique and two singleton alternatives
# give this ratio of normalizing constants after cancelling the isolated node.
log_clique_ratio <- function(shape) lgamma((shape + 1) / 2) - lgamma(shape / 2)
expected_link <- plogis(qlogis(edge_prior) + log_clique_ratio(b_star) - log_clique_ratio(b))

graph_indices <- seq_len(recorded$size_sample_g)
graphs <- recorded$sample_graphs[graph_indices]
weights <- recorded$graph_weights[graph_indices]
trace_indices <- recorded$all_graphs + 1L

# Each retained event records its starting graph. A refresh repeats the graph
# and contributes its own reciprocal total event rate.
stopifnot(identical(sort(graphs), c("000", "100")),
          length(trace_indices) == saved,
          length(recorded$all_weights) == saved,
          all(trace_indices %in% graph_indices),
          any(trace_indices[-1L] == trace_indices[-saved]),
          all(is.finite(recorded$all_weights) & recorded$all_weights > 0 &
              recorded$all_weights <= 1))
trace_totals <- vapply(graph_indices, function(i) {
    sum(recorded$all_weights[trace_indices == i])
}, numeric(1L))
stopifnot(isTRUE(all.equal(trace_totals, weights)))

link_estimates <- c(matrix(averaged$p_links, p, p)[1L, 2L],
                    sum(weights[graphs == "100"]) / sum(weights))
stopifnot(all(abs(link_estimates - expected_link) < 0.012),
          isTRUE(all.equal(link_estimates[1L], link_estimates[2L])),
          isTRUE(all.equal(averaged$K_hat, recorded$K_hat)))

# The Wishart degrees of freedom for a complete component of size q are
# b_star + q - 1, so the optional edge adds one to its endpoints' means.
expected_diagonal <- b_star + c(expected_link, expected_link, 0)
for (K_hat in list(averaged$K_hat, recorded$K_hat)) {
    stopifnot(all(abs(diag(matrix(K_hat, p, p)) - expected_diagonal) < 0.15))
}

# Exercise a single conditional move with nonzero shared precision entries.
local({
    p <- 4L
    n <- 2L
    b <- 4L
    b_star <- b + n
    i <- 2L
    j <- 4L
    other_nodes <- seq_len(p)[-j]
    K_without_edge <- matrix(c(4, 0.5, 0.3, 0, 0.5, 3, -0.4, 0,
                               0.3, -0.4, 2.5, 0.6, 0, 0, 0.6, 3), p)
    D <- matrix(c(3, 0.2, 0, 0.1, 0.2, 2, 0.1, 0.35,
                  0, 0.1, 2, -0.2, 0.1, 0.35, -0.2, 2.5), p)
    Q <- solve(K_without_edge[other_nodes, other_nodes])
    Ts <- chol(solve(D))
    column <- K_without_edge[other_nodes, j]
    edge_precision <- D[j, j] * Q[i, i]
    edge_mean <- -(D[i, j] + D[j, j] * sum(Q[i, ] * column)) / edge_precision
    shared <- matrix(TRUE, p, p)
    shared[i, j] <- shared[j, i] <- shared[j, j] <- FALSE

    for (birth in c(TRUE, FALSE)) {
        K <- K_without_edge
        if (!birth) K[i, j] <- K[j, i] <- -0.5
        G <- 1L * (K != 0)
        diag(G) <- 0L
        prior <- G
        prior[i, j] <- prior[j, i] <- if (birth) 0.99 else 0.01
        expected_graph <- G
        expected_graph[i, j] <- expected_graph[j, i] <- as.integer(birth)

        # The selected edge and the refresh each have rate one. The first
        # uniform draw selects the edge, then only the changed entries are drawn.
        set.seed(1)
        stopifnot(runif(1L) < 0.5)
        new_column <- column
        if (birth) new_column[i] <- rnorm(1L, edge_mean, sqrt(1 / edge_precision))
        schur <- rgamma(1L, b_star / 2, rate = D[j, j] / 2)
        expected_K <- K
        expected_K[other_nodes, j] <- expected_K[j, other_nodes] <- new_column
        expected_K[j, j] <- schur + drop(crossprod(new_column, Q %*% new_column))

        set.seed(1)
        avg <- .C("tgm_bdmcmc_ma", 1L, 0L, G = as.integer(G), as.double(prior),
                  K = as.double(K), p, 1e-8, K_hat = double(p^2), double(p^2),
                  b, b_star, 0L, as.double(D), double(n * p), n, 1, double(p), rep(1, n),
                  PACKAGE = "BDgraph")
        set.seed(1)
        rec <- .C("tgm_bdmcmc_map", 1L, 0L, G = as.integer(G), as.double(prior),
                  as.double(Ts), K = as.double(K), p, 1e-8, integer(1L),
                  all_weights = double(1L), K_hat = double(p^2),
                  strrep("0", p * (p - 1L) / 2L + 1L), double(1L), 0L,
                  b, b_star, as.double(D), as.double(D), 0L, double(n * p), n, 1,
                  double(p), rep(1, n), PACKAGE = "BDgraph")

        stopifnot(identical(rec$all_weights, 0.5))
        for (fit in list(avg, rec)) {
            result <- matrix(fit$K, p)
            stopifnot(identical(fit$G, as.integer(expected_graph)),
                      identical(result[shared], K[shared]),
                      all(result[row(result) != col(result) & expected_graph == 0L] == 0),
                      isSymmetric(result), all(diag(chol(result)) > 0),
                      isTRUE(all.equal(result, expected_K, tolerance = 1e-12)),
                      identical(fit$K_hat, as.double(K)))
        }
    }
})

# With no eligible edges, each reported iteration is one parameter refresh.
fixed_prior <- matrix(0, p, p)
set.seed(23)
fixed_averaged <- sample_averaged(fixed_prior, 30L, 10L)
set.seed(23)
fixed_recorded <- sample_recorded(fixed_prior, 30L, 10L)
stopifnot(identical(fixed_recorded$size_sample_g, 1L),
          identical(fixed_recorded$sample_graphs[1L], "000"),
          all(fixed_recorded$all_graphs == 0L),
          all(fixed_recorded$all_weights == 1),
          fixed_recorded$graph_weights[1L] == 20,
          all(fixed_averaged$p_links == 0),
          !isTRUE(all.equal(fixed_averaged$K_hat, K)),
          isTRUE(all.equal(fixed_averaged$K_hat, fixed_recorded$K_hat)))

# Every fixed-graph iteration draws from the G-Wishart. Use more nodes
# so the test exercises concurrent draws if they run in an OpenMP loop.
rng_prior <- matrix(0, 32L, 32L)
sample_with_threads <- function(threads) {
    invisible(.C("omp_set_num_cores", threads, 0L, PACKAGE = "BDgraph"))
    set.seed(23)
    fit <- sample_recorded(rng_prior, 250L, 10L)
    list(fit = fit, seed = .Random.seed)
}

serial <- sample_with_threads(1L)
threaded <- sample_with_threads(2L)
invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))
stopifnot(identical(threaded$seed, serial$seed),
          isTRUE(all.equal(threaded$fit, serial$fit)))

# Standalone R and C scale updates produce the same draws and advance the
# R random stream by the same amount.
scale_draws <- function(in_C) {
    set.seed(2026)
    invisible(runif(1))
    draws <- update_tu_R(tu, matrix(seq_len(n * p), n, p), matrix(K, p, p),
                         seq_len(p), 1, n, p, in_C = in_C)
    list(draws = draws, next_draw = runif(1))
}
stopifnot(isTRUE(all.equal(scale_draws(TRUE), scale_draws(FALSE))))

raw_data <- matrix(seq_len(n * p), n, p)
warm <- structure(list(last_graph = matrix(0, p, p), last_K = diag(p)),
                  class = "bdgraph")
warm$last_graph[1L, 2L] <- warm$last_graph[2L, 1L] <- 1
warm$last_K[1L, 2L] <- warm$last_K[2L, 1L] <- 0.25

for (save in c(FALSE, TRUE)) {
    set.seed(17)
    progress <- capture.output(fit <- bdgraph(
        raw_data, method = "tgm", jump = 1, iter = 1, burnin = 0,
        g.start = warm, g.prior = fixed_prior, cores = 1, verbose = 1, save = save
    ))
    stopifnot(all(fit$last_graph == 0), fit$K_hat[1L, 2L] == 0,
              any(grepl("done", progress, fixed = TRUE)))

    error <- try(bdgraph(raw_data, method = "tgm", jump = 1, iter = 1, burnin = 1,
                         cores = 1, verbose = FALSE, save = save), silent = TRUE)
    stopifnot(inherits(error, "try-error"))
}

# An eligible edge with negligible prior probability must not hold up the sampler.
rare_prior <- g_prior
rare_prior[1L, 2L] <- rare_prior[2L, 1L] <- 1e-100
fit_rare <- function(save) {
    setTimeLimit(elapsed = 5)
    on.exit(setTimeLimit(elapsed = Inf))
    set.seed(165)
    bdgraph(raw_data, method = "tgm", nu = 7, iter = 12L, burnin = 3L,
            g.prior = rare_prior, cores = 1L, verbose = FALSE, save = save)
}
rare_averaged <- fit_rare(FALSE)
rare_recorded <- fit_rare(TRUE)
stopifnot(identical(rare_recorded$sample_graphs, "000"),
          length(rare_recorded$all_graphs) == 9L,
          all(rare_recorded$all_graphs == 1L),
          identical(rare_recorded$all_weights, rep(1, 9L)),
          identical(rare_recorded$graph_weights, 9),
          all(rare_averaged$p_links == 0),
          all(rare_averaged$last_graph == 0),
          identical(rare_averaged$last_graph, rare_recorded$last_graph),
          identical(rare_averaged$last_K, rare_recorded$last_K),
          isTRUE(all.equal(rare_averaged$K_hat, rare_recorded$K_hat)),
          all(diag(chol(rare_averaged$K_hat)) > 0),
          identical(rare_averaged$nu, 7), identical(rare_recorded$nu, 7))

# The old dimension-dependent default selected multiple edges at this size.
wide_data <- matrix(cos(seq_len(n * 20L)^2), n, 20L)
wide_prior <- matrix(0, 20L, 20L)
wide_prior[1L, 2L] <- wide_prior[2L, 1L] <- edge_prior
fit_wide <- function(...) {
    set.seed(65)
    bdgraph(wide_data, method = "tgm", iter = 251L, burnin = 249L,
            g.prior = wide_prior, cores = 1L, verbose = FALSE, save = TRUE, ...)
}
stopifnot(identical(fit_wide(), fit_wide(jump = 1L)))

expect_tgm_error <- function(argument, value) {
    args <- list(data = raw_data, method = "tgm", iter = 2L,
                 cores = 1L, verbose = FALSE)
    args[[argument]] <- value
    error <- tryCatch(do.call(bdgraph, args), error = identity)
    stopifnot(inherits(error, "error"), grepl(argument, conditionMessage(error), fixed = TRUE))
}
for (algorithm in c("rjmcmc", "bd-dmh", "rj-dmh", "unknown")) {
    expect_tgm_error("algorithm", algorithm)
}
for (jump in list(0, 2, 1.5, NA_real_, Inf, c(1, 1), "1", TRUE, 1 + 0i)) {
    expect_tgm_error("jump", jump)
}
for (nu in list(0, -1, NA_real_, Inf, c(1, 2), "7", TRUE, 7 + 0i)) {
    expect_tgm_error("nu", nu)
}

# Holding the fitted precision or graph draws fixed isolates the Student-t scale.
check_tgm_prediction <- function(predictor, fit) {
    normal <- cauchy <- legacy <- fit
    normal$method <- "ggm"
    cauchy$nu <- 1
    legacy$nu <- NULL
    draws <- 400L

    set.seed(417)
    gaussian <- predictor(normal, iter = draws)
    expected <- gaussian / sqrt(rgamma(draws, fit$nu / 2, rate = fit$nu / 2))
    set.seed(417)
    student <- predictor(fit, iter = draws)
    set.seed(417)
    cauchy_draws <- predictor(cauchy, iter = draws)
    set.seed(417)
    legacy_draws <- predictor(legacy, iter = draws)

    stopifnot(isTRUE(all.equal(student, expected)),
              identical(legacy_draws, cauchy_draws),
              quantile(abs(student), 0.95) < quantile(abs(cauchy_draws), 0.95))
}
check_tgm_prediction(predict, rare_averaged)
check_tgm_prediction(predict, rare_recorded)
check_tgm_prediction(posterior.predict, rare_recorded)
