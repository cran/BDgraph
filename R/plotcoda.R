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
#     To check the convergency of the BDMCMC algorithm                         |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

plotcoda = function(bdgraph.obj, thin = NULL, control = TRUE, main = NULL, verbose = TRUE, ...)
{
    if ((inherits(bdgraph.obj, "bdgraph")) | (inherits(bdgraph.obj, "ssgraph")))
    {
        if (is.null(bdgraph.obj$all_graphs)) stop("'bdgraph.obj' must be an object of function 'bdgraph()' or 'ssgraph()' with option 'save = TRUE'")
        if (is.null(bdgraph.obj$all_graphs)) stop("'bdgraph.obj' must be an object of function 'bdgraph()' or 'ssgraph()' with option 'save = TRUE'")
    } else {
        stop("'bdgraph.obj' must be an object of functions 'bdgraph()', 'bdgraph.mpl()', or 'ssgraph()'")
    }
	
	if (is.null(thin)) thin = ceiling(length(bdgraph.obj$all_graphs) / 1000)
	if (!is.numeric(thin)) stop("'thin' must be a number")
	if (is.matrix(thin)) stop("'thin' must be a number")
	
	sample_graphs = bdgraph.obj$sample_graphs
	p = nrow(bdgraph.obj$last_graph)
	qp = p * (p - 1) / 2
	all_weights = bdgraph.obj$all_weights
	all_graphs = bdgraph.obj$all_graphs

	kept = thin * (1:floor(length(all_graphs) / thin))
	allG_new = all_graphs[kept]
	all_weights_new = all_weights[kept]
	log_weights_new = bdgraph.obj$log_all_weights[kept]
	length_allG_new = length(allG_new)
	result = matrix(0, qp, length_allG_new)
	vec_result = 0 * result[, 1]
	log_scale = -Inf
	sum_weights = 0

	for (g in 1:length_allG_new)
	{
		if (verbose == TRUE)
		{
	        mes = paste(c("Calculation ... in progress : ", floor(100 * g / length_allG_new), "%"), collapse = "")
		    cat(mes, "\r")
		    utils::flush.console()
		}

		if (is.null(log_weights_new))
		{
			weight = all_weights_new[g]
			sum_weights = sum(all_weights_new[seq_len(g)])
		} else {
			log_weight = log_weights_new[g]
			if (log_weight > log_scale)
			{
				rescale = exp(log_scale - log_weight)
				vec_result = vec_result * rescale
				sum_weights = sum_weights * rescale
				log_scale = log_weight
			}
			weight = exp(log_weight - log_scale)
			sum_weights = sum_weights + weight
		}
		which_edge = which(unlist(strsplit(as.character(sample_graphs[allG_new[g]]), "")) == 1)
		vec_result[which_edge] = vec_result[which_edge] + weight
		result[, g] = vec_result / sum_weights
	}

	if (control)
		if (p > 15)
		{
			randomLinks = sample(x = 1:qp, size = (qp - 100), replace = FALSE)
			result[randomLinks, ] = 0
		}
	
	if (verbose == TRUE)
	{
	    mes = paste(c("Calculation ... done.                        "), collapse = "")
	    cat(mes, "\r")
	    cat("\n")
	    utils::flush.console()
	}

	graphics::matplot(x = thin * (1:length_allG_new), y = t(result), type = "l", lty = 1, col = "blue",
		     xlab = "Iteration", ylab = "Posterior link probability", cex.lab = 1.3, cex.axis = 1.2)
		  
	if (is.null(main)) main = "Trace of the Posterior Probabilities of the Links."
	graphics::title(main = main, cex.main = 1.2)
}
      
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
