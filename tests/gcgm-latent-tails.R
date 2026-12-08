library(BDgraph)

p <- 3L
empty <- matrix(0, p, p)
D <- diag(p)
precision <- diag(c(1e6, 1, 1))
start <- structure(list(last_graph = empty, last_K = precision), class = "bdgraph")
x <- cbind(c(3, 2, 1, 0, 3, 2, 1, 0), c(7, 5, 6, 2, 1, 8, 3, 4),
           c(1, 4, 8, 7, 3, 2, 5, 6))
not_cont <- c(1L, 0L, 0L)

# The warm start gives the ordinal coordinate a small conditional standard
# deviation. The first observation then requires a draw in the far upper tail.
fit <- function(data, save) {
    set.seed(51L)
    bdgraph(data, method = "gcgm", algorithm = "bdmcmc", jump = 1L,
            iter = 6L, burnin = 2L, not.cont = not_cont, g.prior = empty,
            g.start = start, save = save, cores = 1L, verbose = FALSE)
}

for (has_missing in c(FALSE, TRUE)) {
    data <- x
    if (has_missing) data[8L, 1L] <- NA

    averaged <- fit(data, FALSE)
    saved <- fit(data, TRUE)
    stopifnot(all(is.finite(saved$last_K)), all(is.finite(saved$K_hat)),
              all(diag(chol(saved$last_K)) > 0),
              identical(averaged$last_K, saved$last_K),
              identical(averaged$K_hat, saved$K_hat),
              identical(saved$all_weights, rep(1, 4L)))
}

# One fixed-graph event exposes the updated scores through the registered
# sampler. Control the first interval to cover both tails with either one or
# two finite bounds. A missing score contributes no bound.
invisible(get_cores(1L, verbose = FALSE))
check_refresh <- function(side, bounded, has_missing) {
    ordinal <- if (bounded) c(2, 1, 3, 0) else c(2, 1, 0)
    ordinal <- side * ordinal
    ranks <- as.integer(rank(ordinal))
    if (has_missing) {
        ordinal <- c(ordinal, side * 100)
        ranks <- c(ranks, -1000L)
    }
    n <- length(ordinal)
    observed <- which(ranks > 0L)
    ordered <- observed[order(ranks[observed])]
    Z <- cbind(ordinal, seq_len(n) / n, rev(seq_len(n)) / n)
    R <- cbind(ranks, integer(n), integer(n))
    Ds <- D + crossprod(Z)

    set.seed(51L)
    updated <- .C("gcgm_bdmcmc_ma", 1L, 0L, as.integer(empty), as.double(empty),
                  as.double(chol(solve(Ds))), as.double(precision), p, 1e-8,
                  Z = as.double(Z), as.integer(R), not_cont, n,
                  as.integer(has_missing), double(p * p), double(p * p),
                  3L, 3L + n, as.double(D), as.double(Ds), 0L, PACKAGE = "BDgraph")
    updated_Z <- matrix(updated$Z, n, p)
    excess <- side * updated_Z[1L, 1L] - 1
    stopifnot(all(is.finite(updated_Z)), all(diff(updated_Z[ordered, 1L]) > 0),
              identical(unname(Z[, -1L]), updated_Z[, -1L]),
              excess > 0, excess < 1e-4)
    if (has_missing) stopifnot(updated_Z[n, 1L] != Z[n, 1L])
}

for (side in c(-1, 1))
    for (bounded in c(FALSE, TRUE))
        for (has_missing in c(FALSE, TRUE))
            check_refresh(side, bounded, has_missing)
