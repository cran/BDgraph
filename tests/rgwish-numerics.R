library(BDgraph)

invisible(.C("omp_set_num_cores", 1L, 0L, PACKAGE = "BDgraph"))

wishart_reference <- function(b, D) {
    p <- nrow(D)
    psi <- matrix(0, p, p)
    diag(psi) <- sqrt(rgamma(p, (b + p - seq_len(p)) / 2, scale = 2))
    psi[upper.tri(psi)] <- rnorm(p * (p - 1L) / 2L)
    crossprod(psi %*% chol(solve(D)))
}

b <- 3.75
D <- matrix(c(2, .4, .25, .4, 1.7, .35, .25, .35, 1.9), 3L)
empty <- matrix(0L, 3L, 3L)
set.seed(43)
expected <- wishart_reference(b, D)
set.seed(43)
stopifnot(isTRUE(all.equal(rwish(p = 3L, b = b, D = D), expected, tolerance = 1e-12)),
          all(is.finite(rwish(p = 2L, b = .Machine$integer.max))))

# For the empty graph, the current sampler zeroes the off-diagonals of the
# initial covariance and then inverts the diagonal matrix.
expected <- diag(1 / diag(solve(expected)))
set.seed(43)
stopifnot(isTRUE(all.equal(rgwish(adj = empty, b = b, D = D), expected, tolerance = 1e-12)))

# The scale is positive definite even though solve(D) rejects it.
scale <- c(1, 2, 1e18)
set.seed(67)
identity_draw <- rwish(p = 3L)
set.seed(67)
scaled_draw <- rwish(p = 3L, D = diag(scale)) * outer(sqrt(scale), sqrt(scale))
stopifnot(isTRUE(all.equal(identity_draw, scaled_draw, tolerance = 1e-12)),
          all(is.finite(rgwish(adj = empty, D = diag(scale)))))

# A common rescaling of D should preserve the graph constraints.
path <- abs(row(diag(4L)) - col(diag(4L))) == 1L
missing <- !path & row(path) != col(path)
for (threshold in c(1e-8, 1)) {
    set.seed(13)
    precision <- 1e-12 * rgwish(adj = path, D = 1e-12 * diag(4L), threshold = threshold)
    partial <- precision / outer(sqrt(diag(precision)), sqrt(diag(precision)))
    stopifnot(max(abs(partial[missing])) < 2e-8, all(diag(chol(precision)) > 0))
}

expect_error <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
expect_error(rwish(n = 1.5))
expect_error(rwish(p = 2.5))
expect_error(rgwish(n = 0L, adj = empty))
expect_error(rgwish(adj = empty, threshold = 0))
expect_error(rgwish(adj = empty, threshold = Inf))
expect_error(gnorm(path, iter = 0L))
expect_error(gnorm(path, iter = 1.5))

complete <- 1L - diag(4L)
degrees <- 3 + 4 - seq_len(4L)
expected <- 3 * log(pi) + 12 * log(2) + sum(lgamma(degrees / 2)) - 12 * log(1e-100)
stopifnot(isTRUE(all.equal(gnorm(complete, D = 1e-100 * diag(4L)), expected, tolerance = 1e-12)))

# With the sole edge (1, 2) and only D[1, 3] correlated, Cholesky completion
# has one nonzero penalty. These unshifted weights all underflow in double precision.
adj <- empty
adj[1L, 2L] <- 1L
rho <- 0.9999
D <- diag(3L)
D[1L, 3L] <- D[3L, 1L] <- rho
b <- 30.5
iter <- 20L
set.seed(71)
log_weights <- replicate(iter, {
    squares <- rgamma(3L, (b + c(1, 0, 0)) / 2, scale = 2)
    rnorm(1L)
    -0.5 * squares[1L] * rho^2 / (1 - rho^2)
})
peak <- max(log_weights)
prefactor <- log(pi) / 2 + (1.5 * b + 1) * log(2) +
    sum(lgamma((b + c(1, 0, 0)) / 2)) - (b + 1) * log1p(-rho^2) / 2
expected <- prefactor + peak + log(mean(exp(log_weights - peak)))
set.seed(71)
stopifnot(all(exp(log_weights) == 0),
          isTRUE(all.equal(gnorm(adj, b, D, iter), expected, tolerance = 1e-10)))

# The selected birth has unit rate. Its normal scale is representable even
# though the product inside sqrt(Ds[2, 2] * qii) would overflow.
Ds <- diag(c(1e200, 1e200, 1))
Ds[1L, 2L] <- Ds[2L, 1L] <- 0.9e200
K <- diag(c(4e-197, 2e-200, 1))
prior <- 0.5 * (adj + t(adj))
set.seed(1)
invisible(runif(1L))
qii <- 1 / K[1L, 1L]
expected <- -0.9 / qii + (rnorm(1L) / sqrt(Ds[2L, 2L])) / sqrt(qii)
set.seed(1)
fit <- .C("ggm_bdmcmc_ma_real", 1L, 0L, G = as.integer(empty), as.double(prior),
          double(1L), K = as.double(K), 3L, 1e-8, K_hat = double(9L), p_links = double(9L),
          3, 4, as.double(Ds), 0L, PACKAGE = "BDgraph")
stopifnot(fit$G[4L] == 1L, abs(fit$K[4L] / expected - 1) < 1e-12)
