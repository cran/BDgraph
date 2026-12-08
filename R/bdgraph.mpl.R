## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
#     Copyright (C) 2012 - 2022  Reza Mohammadi                                |
#                                                                              |
#     This file is part of BDgraph package.                                    |
#                                                                              |
#     BDgraph is free software: you can redistribute it and/or modify it under |
#     the terms of the GNU General Public License as published by the Free     |
#     Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>.|
#                                                                              |
#     Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                          |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
#     BDMCMC algorithm for graphical models based on marginal pseudo-likelihood
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

bdgraph.mpl = function(data, n = NULL, method = "ggm", transfer = TRUE, algorithm = "bdmcmc",
                        iter = 5000, burnin = iter / 2, g.prior = 0.2, g.start = "empty",
                        jump = NULL, alpha = 0.5, save = FALSE,
                        cores = NULL, operator = "or", verbose = TRUE)
{
    if (!is.character(method) || length(method) != 1L ||
        !method %in% c("ggm", "dgm", "dgm-binary"))
        stop("'method' must be 'ggm', 'dgm', or 'dgm-binary'")
    if (!is.character(algorithm) || length(algorithm) != 1L ||
        !algorithm %in% c("bdmcmc", "rjmcmc", "hc"))
        stop("'algorithm' must be 'bdmcmc', 'rjmcmc', or 'hc'")
    if (method == "ggm" && algorithm == "hc")
        stop("'algorithm = \"hc\"' requires 'method = \"dgm\"' or 'method = \"dgm-binary\"'")

    if (is.numeric(verbose) && !is.complex(verbose))
    {
        if (length(verbose) != 1L || !is.finite(verbose) || verbose < 1 || verbose > 100)
            stop("Numeric 'verbose' must be between 1 and 100")
        trace_mcmc = as.integer(verbose)
        verbose = TRUE
    } else {
        if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
            stop("'verbose' must be TRUE, FALSE, or a number between 1 and 100")
        trace_mcmc = if (verbose) 10L else 0L
    }

    if (inherits(data, "sim")) data = data$data
    if (!is.matrix(data) && !is.data.frame(data))
        stop("'data' must be a matrix or data frame")
    if (nrow(data) == 0L) stop("'data' must contain at least one observation")
    if (anyNA(data))
        stop("'bdgraph.mpl()' does not deal with missing values. You could use 'bdgraph()' with method = 'gcgm'")

    discrete = method != "ggm"
    binary = method == "dgm-binary"
    if (discrete && (!is.logical(transfer) || length(transfer) != 1L || is.na(transfer)))
        stop("'transfer' must be TRUE or FALSE")

    p = ncol(data) - as.integer(discrete && !transfer)
    if (p < 3L) stop("Number of variables/nodes ('p') must be more than 2")
    if (as.double(p) * p > .Machine$integer.max || as.double(nrow(data)) * ncol(data) > .Machine$integer.max)
        stop("'data' is too large for the native samplers")
    labels = colnames(data)[seq_len(p)]
    graph_dimnames = if (!is.null(labels)) list(labels, labels)

    if (is.data.frame(data))
    {
        converted = data.matrix(data)
        if (discrete)
        {
            for (j in seq_len(p))
            {
                column = data[[j]]
                if (!is.factor(column) && !is.character(column)) next
                if (binary)
                {
                    values = as.character(column)
                    if (!all(values %in% c("0", "1")))
                        stop("For 'method = \"dgm-binary\"', data must be binary, 0 or 1")
                    converted[, j] = as.integer(values)
                } else {
                    converted[, j] = converted[, j] - 1L
                }
            }
            freq_column = if (!transfer) data[[p + 1L]]
            if (!transfer && !is.numeric(freq_column) && !is.logical(freq_column))
                stop("Discrete frequencies must be nonnegative whole numbers")
        }
        data = converted
    }
    if ((!is.numeric(data) && !is.logical(data)) || is.complex(data))
        stop("'data' must contain numeric values")
    if (any(!is.finite(data))) stop("'data' must contain finite values")

    if (!discrete)
    {
        symmetric = FALSE
        if (nrow(data) == p)
        {
            magnitude = max(abs(data))
            symmetric = magnitude == 0 || isSymmetric(data / magnitude, check.attributes = FALSE)
        }
        if (symmetric && is.null(n)) stop("Please specify the number of observations 'n'")
        if (is.null(n)) n = nrow(data)
        if (!is.numeric(n) || is.complex(n) || length(n) != 1L || !is.finite(n) ||
            n < 1 || n > .Machine$integer.max || n != floor(n))
            stop("'n' must be a positive whole number in the native integer range")
        if (!symmetric && n != nrow(data))
            stop("'n' must match the number of rows in 'data' for 'ggm'")
        if (symmetric && verbose) cat("Input is identified as the covariance matrix \n")
        S = if (symmetric) data else crossprod(data)
        if (any(!is.finite(S))) stop("The Gaussian cross-product matrix must be finite")
    } else {
        if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
            !is.finite(alpha) || alpha <= 0)
            stop("'alpha' must be a positive finite number")
        node_data = data[, seq_len(p), drop = FALSE]
        if (binary)
        {
            if (!all(node_data %in% c(0, 1)))
                stop("For 'method = \"dgm-binary\"', data must be binary, 0 or 1")
            max_range_nodes = rep.int(2L, p)
        } else {
            if (any(node_data < 0 | node_data >= .Machine$integer.max | node_data != floor(node_data)))
                stop("For 'method = \"dgm\"', data must be nonnegative whole numbers in the native integer range")
            max_range_nodes = as.integer(apply(node_data, 2L, max) + 1)
        }
        if (!is.finite(lgamma(alpha)) || !is.finite(lgamma(alpha * max(max_range_nodes))))
            stop("'alpha' is outside the numeric range of the discrete score")

        prepared = if (transfer) BDgraph::transfer(node_data) else data
        freq_data = prepared[, p + 1L]
        if (any(freq_data < 0 | freq_data != floor(freq_data)))
            stop("Discrete frequencies must be nonnegative whole numbers")
        n = sum(freq_data)
        if (n <= 0 || n > .Machine$integer.max)
            stop("The sum of discrete frequencies must be positive and in the native integer range")
        data = prepared[, seq_len(p), drop = FALSE]
        observed = freq_data > 0
        node_data = data[observed, , drop = FALSE]
        freq_data = freq_data[observed]
    }

    if (!is.null(cores) && !identical(cores, "all") &&
        (!is.numeric(cores) || is.complex(cores) || length(cores) != 1L ||
          !is.finite(cores) || cores < 1 || cores > .Machine$integer.max || cores != floor(cores)))
        stop("'cores' must be NULL, 'all', or a positive whole number in the native integer range")
    if (is.null(cores) && p < 16L) cores = 1L
    BDgraph::get_cores(cores = cores, verbose = verbose)

    if (algorithm == "hc")
    {
        if (!is.character(operator) || length(operator) != 1L || !operator %in% c("or", "and"))
            stop("'operator' must be 'or' or 'and'")
        selected_graph = if (binary)
            hill_climb_mpl_binary(data = node_data, freq_data = freq_data, n = n,
                                  alpha = alpha, operator = operator, verbose = verbose)
        else
            hill_climb_mpl(data = node_data, freq_data = freq_data, n = n,
                            max_range_nodes = max_range_nodes, alpha = alpha,
                            operator = operator, verbose = verbose)
        dimnames(selected_graph) = graph_dimnames
        return(structure(list(selected_graph = selected_graph, data = data, method = method),
                           class = "bdgraph"))
    }

    if (!is.numeric(iter) || is.complex(iter) || length(iter) != 1L || !is.finite(iter) ||
        !is.numeric(burnin) || is.complex(burnin) || length(burnin) != 1L || !is.finite(burnin))
        stop("'iter' and 'burnin' must be finite numbers")
    iter = floor(iter)
    burnin = floor(burnin)
    if (iter > .Machine$integer.max || burnin < 0 || burnin >= iter)
        stop("BDgraph requires 0 <= 'burnin' < 'iter' in the native integer range with at least one retained iteration")
    if (!is.logical(save) || length(save) != 1L || is.na(save))
        stop("'save' must be TRUE or FALSE")

    g_prior = BDgraph::get_g_prior(g.prior = g.prior, p = p)
    G = BDgraph::get_g_start(g.start = g.start, g_prior = g_prior, p = p)
    edges = upper.tri(G)
    movable = sum(g_prior[edges] > 0 & g_prior[edges] < 1)
    multi = FALSE
    if (algorithm == "bdmcmc")
    {
        if (is.null(jump)) jump = if (p > 10L && iter > 5000 / p) floor(p / 10) else 1L
        if (!is.numeric(jump) || is.complex(jump) || length(jump) != 1L ||
            !is.finite(jump) || jump < 1 || jump > .Machine$integer.max || jump != floor(jump))
            stop("'jump' must be a positive whole number in the native integer range")
        jump = min(jump, movable)
        multi = jump > 1L
    }

    retained = iter - burnin
    if (verbose) cat(iter, " MCMC sampling ... in progress: \n", sep = "")
    if (movable == 0L)
    {
        # A prior that fixes every edge gives a point mass on the initial graph.
        if (save)
        {
            output = list(sample_graphs = paste0(G[edges], collapse = ""),
                           graph_weights = retained, all_graphs = rep.int(1, retained),
                           all_weights = rep.int(1, retained))
        } else {
            p_links = matrix(0, p, p, dimnames = graph_dimnames)
            p_links[edges] = G[edges]
            output = list(p_links = p_links)
        }
        output$last_graph = matrix(as.integer(G), p, p, dimnames = graph_dimnames)
        if (verbose) cat(" done")
    } else {
        args = list(as.integer(iter), as.integer(burnin), G = as.integer(G), as.double(g_prior))
        if (discrete)
        {
            args = c(args, list(as.integer(node_data), as.integer(freq_data), nrow(node_data)))
            # The general discrete RJ sampler also implements the two-level Dirichlet score.
            if (!binary || algorithm == "rjmcmc") args = c(args, list(max_range_nodes))
            args = c(args, list(as.double(alpha)))
        } else {
            args = c(args, list(as.double(S)))
        }
        args = c(args, list(as.integer(n), as.integer(p)))

        if (save)
        {
            string_g = strrep("0", sum(edges) + 1L)
            if (verbose && p > 50L && iter > 20000L)
            {
                cat("  Estimated memory for saved graphs: ")
                print(retained * utils::object.size(string_g), units = "auto")
            }
            args = c(args, list(all_graphs = integer(retained), all_weights = rep.int(1, retained),
                                 sample_graphs = rep.int(string_g, retained), graph_weights = rep.int(1, retained),
                                 size_sample_g = 0L))
            if (multi) args = c(args, list(counter_all_g = 0L))
        } else {
            args = c(args, list(p_links = numeric(p * p)))
        }
        if (multi) args = c(args, list(as.integer(jump)))

        suffix = if (binary && algorithm == "bdmcmc") "_binary" else ""
        sampler = paste0(if (discrete) "dgm" else "ggm", "_", algorithm, "_mpl", suffix,
                          if (save) "_map" else "_ma", if (multi) "_multi_update" else "")
        args = c(args, list(trace_mcmc))
        if (save && algorithm == "bdmcmc")
        {
            sampler = paste0(sampler, "_scaled")
            args = c(args, list(log_weight_scale = 0, log_all_weights = numeric(retained)))
        }
        result = do.call(.C, c(list(sampler), args, list(PACKAGE = "BDgraph")))
        last_graph = matrix(result$G, p, p, dimnames = graph_dimnames)
        if (save)
        {
            graphs = seq_len(result$size_sample_g)
            draws = seq_len(if (multi) result$counter_all_g else retained)
            output = list(sample_graphs = result$sample_graphs[graphs],
                           graph_weights = result$graph_weights[graphs],
                           all_graphs = result$all_graphs[draws] + 1,
                           all_weights = result$all_weights[draws])
            if (!is.null(result$log_weight_scale) && result$log_weight_scale != 0)
            {
                output$log_weight_scale = result$log_weight_scale
                output$log_all_weights = result$log_all_weights[draws]
            }
        } else {
            p_links = matrix(result$p_links, p, p, dimnames = graph_dimnames)
            if (algorithm == "rjmcmc") p_links = p_links / retained
            p_links[lower.tri(p_links, diag = TRUE)] = 0
            output = list(p_links = p_links)
        }
        output$last_graph = last_graph
    }
    output$data = data
    output$method = method
    structure(output, class = "bdgraph")
}
