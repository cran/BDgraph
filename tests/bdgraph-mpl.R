library(BDgraph)

expect_error <- function(expr, argument) {
    error <- tryCatch({ force(expr); NULL }, error = conditionMessage)
    stopifnot(is.character(error), grepl(argument, error, fixed = TRUE))
}

set.seed(162L)
gaussian <- matrix(rnorm(80L), 20L, 4L,
                   dimnames = list(NULL, c("a", "b", "c", "d")))
binary <- as.matrix(expand.grid(a = 0:1, b = 0:1, c = 0:1, d = 0:1))
binary <- binary[rep(seq_len(nrow(binary)), times = rep(1:4, 4L)), , drop = FALSE]
discrete <- binary
discrete[3:8, 1L] <- 2L

scatter <- crossprod(gaussian)
rownames(scatter) <- letters[5:8]
expect_error(bdgraph.mpl(scatter, verbose = FALSE), "n")
set.seed(51L)
raw_fit <- bdgraph.mpl(gaussian, iter = 7.9, burnin = 2.9, verbose = FALSE)
set.seed(51L)
scatter_fit <- bdgraph.mpl(scatter, n = nrow(gaussian), iter = 7L, burnin = 2L,
                          verbose = FALSE)
stopifnot(identical(raw_fit$last_graph, scatter_fit$last_graph),
          isTRUE(all.equal(raw_fit$p_links, scatter_fit$p_links)))
expect_error(bdgraph.mpl(gaussian, iter = 4L, burnin = 4L, verbose = FALSE), "burnin")
expect_error(bdgraph.mpl(gaussian, iter = 4L, burnin = -1L, verbose = FALSE), "burnin")
expect_error(bdgraph.mpl(gaussian, method = "unknown", verbose = FALSE), "method")
expect_error(bdgraph.mpl(gaussian, algorithm = "unknown", verbose = FALSE), "algorithm")
expect_error(bdgraph.mpl(gaussian, algorithm = "hc", verbose = FALSE), "hc")
expect_error(bdgraph.mpl(gaussian, jump = 0L, verbose = FALSE), "jump")
expect_error(bdgraph.mpl(gaussian, g.start = "unknown", verbose = FALSE), "g.start")
expect_error(bdgraph.mpl(gaussian, cores = 0L, verbose = FALSE), "cores")
expect_error(bdgraph.mpl(gaussian, cores = 1.5, verbose = FALSE), "cores")
expect_error(bdgraph.mpl(gaussian, cores = "unknown", verbose = FALSE), "cores")
expect_error(bdgraph.mpl(binary + 0.25, method = "dgm-binary", verbose = FALSE), "binary")
expect_error(bdgraph.mpl(discrete, method = "dgm", alpha = 0, verbose = FALSE), "alpha")
expect_error(bdgraph.mpl(cbind(binary[, 1:2], 1L), method = "dgm", transfer = FALSE,
                         verbose = FALSE), "variables")
expect_error(bdgraph.mpl(cbind(binary, -1L), method = "dgm", transfer = FALSE,
                         verbose = FALSE), "frequenc")

fit <- function(data, method, algorithm, jump = 1L, save = FALSE,
                verbose = FALSE, transfer = TRUE, g.prior = 0.2,
                iter = 7L, burnin = 2L) {
    set.seed(68L)
    bdgraph.mpl(data, method = method, algorithm = algorithm, jump = jump, save = save,
                verbose = verbose, transfer = transfer, g.prior = g.prior, cores = 1L,
                iter = iter, burnin = burnin)
}

check_recorded <- function(saved, averaged) {
    size <- length(saved$sample_graphs)
    expected_weights <- vapply(seq_len(size), function(i) {
        sum(saved$all_weights[saved$all_graphs == i])
    }, numeric(1L))
    posterior <- unname(plinks(saved, round = Inf))
    stopifnot(size > 0L, !anyDuplicated(saved$sample_graphs),
              all(nchar(saved$sample_graphs) == choose(ncol(saved$last_graph), 2)),
              length(saved$all_graphs) == length(saved$all_weights),
              all(saved$all_graphs %in% seq_len(size)),
              all(is.finite(saved$all_weights) & saved$all_weights > 0),
              isTRUE(all.equal(saved$graph_weights, expected_weights, tolerance = 1e-12)),
              identical(saved$last_graph, averaged$last_graph),
              all(is.finite(posterior)), all(posterior >= 0 & posterior <= 1 + 1e-12),
              isTRUE(all.equal(posterior, unname(averaged$p_links), tolerance = 1e-12)))
}

datasets <- list(ggm = gaussian, dgm = discrete, `dgm-binary` = binary)
for (method in names(datasets)) {
    data <- datasets[[method]]
    for (algorithm in c("bdmcmc", "rjmcmc")) {
        for (jump in if (algorithm == "bdmcmc") c(1L, 3L) else 1L) {
            quiet <- capture.output({
                saved <- fit(data, method, algorithm, jump, save = TRUE)
                averaged <- fit(data, method, algorithm, jump)
            })
            stopifnot(!any(grepl("%->|done", quiet)))
            check_recorded(saved, averaged)

            for (save in c(FALSE, TRUE)) {
                output <- capture.output(reported <- fit(data, method, algorithm, jump,
                                                         save = save, verbose = 1L))
                stopifnot(any(grepl("done", output, fixed = TRUE)),
                          identical(reported, if (save) saved else averaged))
            }
        }
    }
}

# A three-edge batch must stop at burn-in and at the final iteration.
for (method in names(datasets)) {
    data <- datasets[[method]]
    before <- fit(data, method, "bdmcmc", jump = 3L, iter = 2L, burnin = 0L)
    saved <- fit(data, method, "bdmcmc", jump = 3L, iter = 3L, burnin = 2L, save = TRUE)
    expected_first <- paste0(before$last_graph[upper.tri(before$last_graph)], collapse = "")
    stopifnot(length(saved$all_graphs) == 1L,
              identical(saved$sample_graphs[saved$all_graphs], expected_first))
}

# Exact prior probabilities lock edges even when a batch requests several flips.
fixed <- matrix(0L, 4L, 4L)
fixed[1L, 3L] <- fixed[3L, 1L] <- 1L
partly_fixed <- fixed
partly_fixed[2L, 4L] <- partly_fixed[4L, 2L] <- 0.5
upper <- upper.tri(fixed)
for (method in names(datasets)) {
    data <- datasets[[method]]
    for (algorithm in c("bdmcmc", "rjmcmc")) {
        saved <- fit(data, method, algorithm, jump = 3L, save = TRUE, g.prior = fixed)
        averaged <- fit(data, method, algorithm, jump = 3L, g.prior = fixed)
        check_recorded(saved, averaged)
        stopifnot(all(saved$last_graph == fixed), all(averaged$p_links[upper] == fixed[upper]),
                  identical(saved$all_weights, rep(1, 5L)))
    }
    averaged <- fit(data, method, "bdmcmc", jump = 3L, g.prior = partly_fixed)
    locked <- upper & partly_fixed != 0.5
    stopifnot(all(averaged$last_graph[locked] == fixed[locked]),
              all(averaged$p_links[locked] == fixed[locked]))
}

# A single observed configuration retains its matrix shape with either input form.
constant <- matrix(0L, 8L, 3L)
compressed <- matrix(c(0L, 0L, 0L, 8L), nrow = 1L)
for (method in c("dgm", "dgm-binary")) {
    fit_raw <- fit(constant, method, "bdmcmc", save = TRUE)
    fit_counts <- fit(compressed, method, "bdmcmc", save = TRUE, transfer = FALSE)
    stopifnot(identical(fit_raw$sample_graphs, fit_counts$sample_graphs),
              identical(fit_raw$all_weights, fit_counts$all_weights),
              identical(dim(fit_raw$data), c(1L, 3L)))
}

large_counts <- rbind(c(0L, 0L, 0L), c(256L, 0L, 0L), c(0L, 0L, 0L))
grouped <- transfer(large_counts)
stopifnot(nrow(grouped) == 2L,
          grouped[match(c(0L, 256L), grouped[, 1L]), 4L] == c(2L, 1L))

# Both methods use the same score for two-state data with identical state spaces.
binary_rj <- fit(binary, "dgm-binary", "rjmcmc", save = TRUE)
discrete_rj <- fit(binary, "dgm", "rjmcmc", save = TRUE)
stopifnot(identical(binary_rj$sample_graphs, discrete_rj$sample_graphs),
          identical(binary_rj$all_graphs, discrete_rj$all_graphs))

# The discrete score is a sum of Dirichlet-multinomial scores over observed blankets.
discrete_score <- function(data, frequencies, node, blanket, cardinalities, alpha = 0.5) {
    keys <- if (length(blanket)) {
        apply(data[, blanket, drop = FALSE], 1L, paste, collapse = ",")
    } else {
        rep("", nrow(data))
    }
    configurations <- split(seq_len(nrow(data)), keys)
    states <- seq_len(cardinalities[node]) - 1L
    sum(vapply(configurations, function(rows) {
        counts <- vapply(states, function(state) {
            sum(frequencies[rows][data[rows, node] == state])
        }, numeric(1L))
        sum(lgamma(counts + alpha) - lgamma(alpha)) +
            lgamma(length(states) * alpha) - lgamma(sum(counts) + length(states) * alpha)
    }, numeric(1L)))
}

check_discrete_score <- function(data, frequencies, node, blanket, cardinalities, alpha = 0.5) {
    expected <- discrete_score(data, frequencies, node, blanket, cardinalities, alpha)
    native <- .C("log_mpl_dis", as.integer(node - 1L), as.integer(blanket - 1L),
                 as.integer(length(blanket)), score = double(1L), as.integer(data),
                 as.integer(frequencies), as.integer(length(frequencies)), as.integer(cardinalities),
                 as.double(alpha), as.integer(sum(frequencies)), PACKAGE = "BDgraph")
    stopifnot(isTRUE(all.equal(native$score, expected, tolerance = 1e-12)))
}

counts <- transfer(discrete)
for (blanket in list(integer(), 2L, 2:4)) {
    check_discrete_score(counts[, 1:4], counts[, 5L], 1L, blanket, c(3L, 2L, 2L, 2L))
    check_discrete_score(matrix(0L, 1L, 4L), 8L, 1L, blanket, rep(2L, 4L))
}

# Check the waiting time after each multi-edge update against a fresh score.
edge_ends <- which(upper, arr.ind = TRUE)
for (method in c("dgm", "dgm-binary")) {
    data <- datasets[[method]]
    categories <- apply(data, 2L, max) + 1L
    saved <- fit(data, method, "bdmcmc", jump = 3L, save = TRUE, iter = 16L, burnin = 0L)
    score_graph <- function(graph) {
        sum(vapply(seq_len(ncol(data)), function(node) {
            discrete_score(data, rep.int(1L, nrow(data)), node, which(graph[, node] == 1L),
                           categories)
        }, numeric(1L)))
    }
    expected_weights <- vapply(strsplit(saved$sample_graphs, "", fixed = TRUE), function(bits) {
        graph <- matrix(0L, ncol(data), ncol(data))
        graph[upper] <- as.integer(bits)
        graph <- graph + t(graph)
        current_score <- score_graph(graph)
        rates <- apply(edge_ends, 1L, function(edge) {
            i <- edge[1L]
            j <- edge[2L]
            change <- 1L - 2L * graph[i, j]
            graph[i, j] <- graph[j, i] <- 1L - graph[i, j]
            exp(min(0, score_graph(graph) - current_score + change * qlogis(0.2)))
        })
        1 / sum(rates)
    }, numeric(1L))
    stopifnot(isTRUE(all.equal(saved$all_weights, expected_weights[saved$all_graphs],
                               tolerance = 1e-10)))
}

# A valid tiny prior can make every initial birth rate underflow on its natural scale.
tiny_prior <- .Machine$double.xmin * .Machine$double.eps
orthogonal <- rbind(diag(4L), matrix(0, 96L, 4L))
saved <- fit(orthogonal, "ggm", "bdmcmc", g.prior = tiny_prior, save = TRUE,
             iter = 4L, burnin = 0L)
averaged <- fit(orthogonal, "ggm", "bdmcmc", g.prior = tiny_prior,
                iter = 4L, burnin = 0L)
stopifnot(length(saved$all_weights) == 4L,
          all(is.finite(saved$all_weights)), any(saved$all_weights > 0),
          all(is.finite(averaged$p_links)),
          isTRUE(all.equal(unname(plinks(saved, round = Inf)), unname(averaged$p_links))))
stopifnot(length(saved$log_all_weights) == length(saved$all_weights),
          is.finite(saved$log_weight_scale), saved$log_weight_scale > 0)
trim <- 3L
positions <- seq.int(trim + 1L, length(saved$all_graphs))
stopifnot(all(saved$all_weights[positions] == 0))
logs <- saved$log_all_weights[positions]
weights <- exp(logs - max(logs))
history <- vapply(strsplit(saved$sample_graphs[saved$all_graphs[positions]], "", fixed = TRUE),
                  as.integer, integer(sum(upper)))
expected <- drop(history %*% weights) / sum(weights)
stopifnot(isTRUE(all.equal(plinks(saved, round = Inf, burnin = trim)[upper], expected)))

# Gaussian edge odds are invariant to a uniform change in measurement units.
baseline <- fit(gaussian, "ggm", "bdmcmc", jump = 3L, save = TRUE)
for (scale in c(1e-100, 1e100)) {
    scaled <- fit(scale * gaussian, "ggm", "bdmcmc", jump = 3L, save = TRUE)
    stopifnot(identical(scaled$sample_graphs, baseline$sample_graphs),
              identical(scaled$all_graphs, baseline$all_graphs),
              isTRUE(all.equal(scaled$all_weights, baseline$all_weights, tolerance = 1e-9)))
}
square_raw <- diag(4L)
square_raw[1L, 2L] <- 0.5
baseline_square <- fit(square_raw, "ggm", "bdmcmc", save = TRUE)
scaled_square <- fit(1e-100 * square_raw, "ggm", "bdmcmc", save = TRUE)
stopifnot(identical(scaled_square$sample_graphs, baseline_square$sample_graphs),
          isTRUE(all.equal(scaled_square$all_weights, baseline_square$all_weights, tolerance = 1e-9)))

# Duplicate predictors rule out singular local families while allowing other moves.
rank_deficient <- orthogonal
rank_deficient[, 2L] <- rank_deficient[, 1L]
saved <- fit(rank_deficient, "ggm", "bdmcmc", jump = 3L, g.prior = 0.9, save = TRUE)
averaged <- fit(rank_deficient, "ggm", "bdmcmc", jump = 3L, g.prior = 0.9)
check_recorded(saved, averaged)
stopifnot(averaged$p_links[1L, 2L] == 0, saved$last_graph[1L, 2L] == 0)

# A singular family can still produce a positive Cholesky pivot from roundoff.
set.seed(2L)
nonorthogonal <- matrix(rnorm(80L), 20L, 4L)
nonorthogonal[, 2L] <- nonorthogonal[, 1L]
for (algorithm in c("bdmcmc", "rjmcmc")) {
    duplicate_fit <- fit(nonorthogonal, "ggm", algorithm, jump = 3L, g.prior = 0.9)
    stopifnot(duplicate_fit$p_links[1L, 2L] == 0, duplicate_fit$last_graph[1L, 2L] == 0)
}
