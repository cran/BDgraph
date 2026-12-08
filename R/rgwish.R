## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
#     Copyright (C) 2012 - 2021  Reza Mohammadi                                |
#                                                                              |
#     This file is part of BDgraph package.                                    |
#                                                                              |
#     BDgraph is free software: you can redistribute it and/or modify it under |
#     the terms of the GNU General Public License as published by the Free     |
#     Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>.|
#                                                                              |
#     Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                          |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
#     Sampling from G-Wishart distribution                                     |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

rgwish = function(n = 1, adj = NULL, b = 3, D = NULL, threshold = 1e-8)
{
    validate_wishart_draws(n, b)
    if (!is.numeric(threshold) || is.complex(threshold) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold <= 0)
        stop("'threshold' must be a positive finite number")
    if (is.null(adj)) stop("'adj' must be determined")

    G <- adj
    if (inherits(adj, "sim")) G <- adj$G
    if (inherits(adj, c("bdgraph", "ssgraph"))) G <- BDgraph::select(adj)
    if (!is.matrix(G) || nrow(G) < 1L || nrow(G) != ncol(G))
        stop("'adj' must specify a nonempty square adjacency matrix")
    if (!(is.numeric(G) || is.logical(G)) || is.complex(G) ||
        anyNA(G) || any(G != 0 & G != 1))
        stop("Elements of matrix 'adj' must be 0 or 1")

    G <- unclass(G)
    diag(G) <- 0
    if (!isSymmetric(G, check.attributes = FALSE)) {
        G[lower.tri(G)] <- 0
        G <- G + t(G)
    }

    p <- nrow(G)
    if (p > sqrt(.Machine$integer.max)) stop("'adj' is too large for native sampling")
    if (is.null(D)) D <- diag(p)
    if (sum(G) == p * (p - 1)) return(rwish(n = n, p = p, b = b, D = D))

    Ti <- as.double(wishart_scale_factor(D, p))
    G <- as.integer(G)
    b <- as.double(b)
    threshold <- as.double(threshold)
    K <- double(p * p)
    samples <- array(0, c(p, p, n))
    for (i in seq_len(n)) {
        result <- .C("rgwish_c_real", G, Ti, K = K, b, p, threshold, PACKAGE = "BDgraph")
        samples[, , i] <- result$K
    }
    if (n == 1L) dim(samples) <- c(p, p)
    samples
}
   
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

