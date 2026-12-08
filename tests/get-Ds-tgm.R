library(BDgraph)

data <- matrix(c(2, 3, 5, -1, 4, 8), nrow = 3L)
n <- nrow(data)
p <- ncol(data)
D <- matrix(c(2, 0.5, 0.5, 3), nrow = p)
S <- double(p * p)
Ds <- double(p * p)

# Reuse the output buffers with different weights and means, as the samplers do.
for (iteration in 1:2) {
    tu <- c(0, 4, 0.25) / iteration
    mu <- c(1, 2) * iteration
    result <- .C("get_Ds_tgm", as.double(data), as.double(D), mu, tu,
                 Ds = Ds, S = S, n, p, PACKAGE = "BDgraph")
    S <- result$S
    Ds <- result$Ds

    expected_S <- crossprod(sqrt(tu) * sweep(data, 2L, mu, "-"))
    stopifnot(isTRUE(all.equal(matrix(S, p, p), expected_S)),
              isTRUE(all.equal(matrix(Ds, p, p), D + expected_S)))
}
