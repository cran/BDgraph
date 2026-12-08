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
#     Sampling from Wishart distribution                                       |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

rwish = function(n = 1, p = 2, b = 3, D = diag(p))
{
    validate_wishart_draws(n, b)
    if (!is.numeric(p) || is.complex(p) || length(p) != 1L || !is.finite(p) ||
        p < 1 || p != floor(p) || p > sqrt(.Machine$integer.max))
        stop("'p' must be a positive whole number with p^2 in the native integer range")

    Ti <- as.double(wishart_scale_factor(D, p))
    b <- as.double(b)
    p <- as.integer(p)
    K <- double(p * p)
    samples <- array(0, c(p, p, n))
    for (i in seq_len(n)) {
        result <- .C("rwish_c_real", Ti, K = K, b, p, PACKAGE = "BDgraph")
        samples[, , i] <- result$K
    }
    if (n == 1L) dim(samples) <- c(p, p)
    samples
}

validate_wishart_draws <- function(n, b)
{
    if (!is.numeric(n) || is.complex(n) || length(n) != 1L || !is.finite(n) ||
        n < 1 || n != floor(n) || n > .Machine$integer.max)
        stop("'n' must be a positive whole number in the native integer range")
    if (!is.numeric(b) || is.complex(b) || length(b) != 1L || !is.finite(b) || b <= 2)
        stop("'b' must be a finite number greater than 2")
}

wishart_scale_factor <- function(D, p)
{
    if (inherits(D, "Matrix")) D <- as.matrix(D)
    if (!is.matrix(D) || nrow(D) != p || ncol(D) != p)
        stop("'D' must be a p by p matrix")
    if (!is.numeric(D) || is.complex(D) || any(!is.finite(D)) ||
        !isSymmetric(D, check.attributes = FALSE))
        stop("'D' must be a finite symmetric positive definite matrix")

    # Reverse the order so the upper triangular factor R satisfies D = R %*% t(R).
    reverse <- rev(seq_len(p))
    R <- t(chol(D[reverse, reverse, drop = FALSE]))[reverse, reverse, drop = FALSE]
    backsolve(R, diag(p))
}
    
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

