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
#     To compute the normalizing constant of G-Wishart distribution based on   |
#     Monte Carlo algorithm according to below paper                           |   
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
#     Atay-Kayis & Massam (2005). A monte carlo method for computing the       |
#  marginal likelihood in nondecomposable Gaussian graphical models, Biometrika|    
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

gnorm = function(adj, b = 3, D = diag(ncol(adj)), iter = 100)
{
    if (!is.numeric(b) || is.complex(b) || length(b) != 1L || !is.finite(b) || b < 3)
        stop("'b' must be a finite number greater than or equal to 3")
    if (!is.numeric(iter) || is.complex(iter) || length(iter) != 1L || !is.finite(iter) ||
        iter < 1L || iter != floor(iter) || iter > .Machine$integer.max)
        stop("'iter' must be a positive integer within the native integer range")
    if (missing(adj) || !is.matrix(adj) || nrow(adj) < 1L || nrow(adj) != ncol(adj))
        stop("'adj' must be a nonempty square matrix")

    G <- unclass(adj)
    if (!(is.numeric(G) || is.logical(G)) || is.complex(G) || anyNA(G) || any(G != 0 & G != 1))
        stop("Elements of matrix 'adj' must be 0 or 1")
    G[lower.tri(G, diag = TRUE)] <- 0
    p <- nrow(G)
    Ti <- wishart_scale_factor(D, p)

    nu <- rowSums(G)
    size_graph <- sum(nu)
    if (size_graph == 0)
        return(p * (b / 2 * log(2) + lgamma(b / 2)) - b / 2 * sum(log(diag(D))))

    diag_Ti <- diag(Ti)
    log_prefactor <- size_graph / 2 * log(pi) + (p * (b / 2) + size_graph) * log(2) +
        sum(lgamma((b + nu) / 2)) + sum((b + nu + colSums(G)) * log(diag_Ti))
    # For the complete graph the prefactor is exact, with log(det(D)) = -2 * sum(log(diag(Ti))).
    if (size_graph == p * ((p - 1) / 2))
        return(log_prefactor)

    H <- sweep(Ti, 2L, diag_Ti, "/")
    if (any(!is.finite(H))) stop("The normalized Cholesky factor of 'D' exceeds the numeric range")
    check_H <- all(H[upper.tri(H)] == 0)
    result <- .C("log_exp_mc_real", as.integer(G), as.integer(nu), as.double(b),
                  as.double(H), as.integer(check_H), as.integer(iter), as.integer(p),
                  f_T = double(iter), PACKAGE = "BDgraph")

    log_weights <- -result$f_T / 2
    largest <- max(log_weights)
    if (!is.finite(largest)) stop("Could not compute any finite G-Wishart Monte Carlo log weights")
    log_prefactor + (largest + log(mean(exp(log_weights - largest))))
}
  
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

