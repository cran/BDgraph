library(BDgraph)

observations <- cbind(c(3, 2, 1, 0, 3, 2, 1, 0), c(7, 5, 6, 2, 1, 8, 3, 4) / 8,
                     c(1, 4, 8, 7, 3, 2, 5, 6) / 8)
configurations <- rbind(
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("bdmcmc", "bd-dmh"),
                jump = c(1L, 2L), stringsAsFactors = FALSE),
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("rjmcmc", "rj-dmh"),
                jump = 1L, stringsAsFactors = FALSE),
    data.frame(method = "tgm", algorithm = "bdmcmc", jump = 1L)
)
p <- ncol(observations)
iter <- 8L
burnin <- 3L
retained <- iter - burnin
empty <- matrix(0L, p, p)
path <- 1L * (abs(row(empty) - col(empty)) == 1L)
upper <- upper.tri(empty)

fit_fixed <- function(configuration, G, save) {
    set.seed(21L)
    invisible(capture.output(result <- bdgraph(
        observations, method = configuration$method, algorithm = configuration$algorithm,
        jump = configuration$jump, iter = iter, burnin = burnin, not.cont = c(1L, 0L, 0L),
        g.prior = G, g.start = "full", cores = 1L, verbose = FALSE, save = save
    )))
    result
}

check_precision <- function(K, G) {
    stopifnot(identical(dim(K), dim(G)), all(is.finite(K)), isSymmetric(K),
              all(diag(chol(K)) > 0))
    # The projection sampler enforces graph zeros up to numerical tolerance.
    partial_precision <- K / outer(sqrt(diag(K)), sqrt(diag(K)))
    stopifnot(all(abs(partial_precision[upper.tri(G) & G == 0L]) <= 1e-8))
}

warm_start <- structure(list(last_graph = path), class = "bdgraph")
for (method in c("ggm", "gcgm", "tgm")) {
    set.seed(21L)
    invisible(capture.output(fit <- bdgraph(
        observations, method = method, iter = iter, burnin = iter - 1L,
        not.cont = c(1L, 0L, 0L), g.prior = path, g.start = warm_start,
        cores = 1L, verbose = FALSE, save = TRUE
    )))
    stopifnot(all(fit$last_graph == path), identical(fit$all_weights, 1),
              identical(fit$all_graphs, 1))
    check_precision(fit$K_hat, path)
    check_precision(fit$last_K, path)
}

# With a free graph this dimension and iteration count select jump = 2 by default.
wide_observations <- observations[, rep(seq_len(p), length.out = 20L)]
wide_empty <- matrix(0L, ncol(wide_observations), ncol(wide_observations))
set.seed(21L)
invisible(capture.output(fit <- bdgraph(
    wide_observations, method = "tgm", iter = 251L, burnin = 250L,
    g.prior = wide_empty, cores = 1L, verbose = FALSE, save = TRUE
)))
stopifnot(all(fit$last_graph == wide_empty), identical(fit$all_weights, 1),
          identical(fit$all_graphs, 1))
check_precision(fit$K_hat, wide_empty)
check_precision(fit$last_K, wide_empty)

for (G in list(empty, path)) {
    graph_string <- paste0(G[upper], collapse = "")
    for (i in seq_len(nrow(configurations))) {
        configuration <- configurations[i, ]
        saved <- fit_fixed(configuration, G, save = TRUE)
        compact <- fit_fixed(configuration, G, save = FALSE)
        stopifnot(all(saved$last_graph == G), all(compact$last_graph == G),
                  all(plinks(saved, round = Inf)[upper] == G[upper]),
                  identical(plinks(saved, round = Inf), plinks(compact, round = Inf)),
                  isTRUE(all.equal(saved$K_hat, compact$K_hat, tolerance = 1e-12)),
                  isTRUE(all.equal(saved$last_K, compact$last_K, tolerance = 1e-12)),
                  identical(saved$sample_graphs, graph_string),
                  identical(saved$all_weights, rep(1, retained)),
                  length(saved$all_graphs) == retained, all(saved$all_graphs == 1L),
                  length(saved$graph_weights) == 1L, saved$graph_weights == retained)
        check_precision(saved$K_hat, G)
        check_precision(saved$last_K, G)
    }
}

# Supply the discrete-Weibull marginals so these cases cover the graph sampler.
dw_counts <- cbind(observations[, 1L], floor(5 * observations[, 2L]),
                   floor(6 * observations[, 3L]))
fit_fixed_dw <- function(G, jump, save, iterations = iter, warmup = burnin,
                         start = "full", data = dw_counts) {
    set.seed(21L)
    invisible(capture.output(result <- bdgraph.dw(
        data, q = rep(0.55, p), beta = rep(1.3, p), iter = iterations,
        burnin = warmup, g.prior = G, g.start = start, jump = jump,
        cores = 1L, verbose = FALSE, save = save
    )))
    result
}

check_fixed_dw <- function(fit, G, draws, save) {
    links <- G
    links[!upper] <- 0L
    stopifnot(all(fit$last_graph == G), all(plinks(fit, round = Inf) == links))
    check_precision(fit$K_hat, G)
    check_precision(fit$last_K, G)
    if (save) {
        stopifnot(identical(fit$sample_graphs, paste0(G[upper], collapse = "")),
                  length(fit$all_graphs) == draws, all(fit$all_graphs == 1L),
                  identical(fit$all_weights, rep(1, draws)),
                  length(fit$graph_weights) == 1L, fit$graph_weights == draws)
    }
}

for (G in list(empty, path)) {
    reference <- fit_fixed_dw(G, jump = 1L, save = FALSE)
    for (jump in c(1L, 2L)) {
        for (save in c(FALSE, TRUE)) {
            fit <- fit_fixed_dw(G, jump, save)
            check_fixed_dw(fit, G, retained, save)
            stopifnot(identical(fit$K_hat, reference$K_hat),
                      identical(fit$last_K, reference$last_K))
        }
    }
}

# Burn-in changes retention, and the final post-refresh draw is unchanged.
reference <- fit_fixed_dw(path, jump = 1L, save = TRUE)
incompatible_start <- structure(list(last_graph = path, last_K = diag(p) + 0.2),
                               class = "bdgraph")
single <- fit_fixed_dw(path, jump = 2L, save = TRUE, warmup = iter - 1L,
                       start = incompatible_start)
check_fixed_dw(single, path, draws = 1L, save = TRUE)
stopifnot(identical(unname(single$K_hat), single$last_K),
          identical(single$last_K, reference$last_K))

# The shift preserves data ranks but changes the discrete-Weibull latent bounds.
shifted <- fit_fixed_dw(path, jump = 1L, save = FALSE, data = dw_counts + 2)
stopifnot(!isTRUE(all.equal(shifted$K_hat, reference$K_hat)))

for (limits in list(c(0, 0), c(iter, -1), c(iter, iter), c(iter, NA_real_),
                    c(Inf, 0), c(.Machine$integer.max + 1, 0))) {
    error <- tryCatch(fit_fixed_dw(empty, jump = 1L, save = FALSE,
                                   iterations = limits[1L], warmup = limits[2L]),
                      error = identity)
    stopifnot(inherits(error, "error"), grepl("iter|burnin", conditionMessage(error)))
}
