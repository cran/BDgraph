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
#     For count data: to transfer raw data for the algorithm                   |
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

transfer = function(r_data)
{
	if (inherits(r_data, "sim")) r_data <- r_data$data
	if (is.data.frame(r_data)) r_data <- data.matrix(r_data)
	if (!is.matrix(r_data) || (!is.numeric(r_data) && !is.logical(r_data)) ||
	    is.complex(r_data))
	    stop("'r_data' must be a matrix or data frame of whole numbers")
	if (any(!is.finite(r_data)) ||
	    any(abs(r_data) > .Machine$integer.max | r_data != floor(r_data)))
	    stop("'r_data' must contain finite whole numbers in the native integer range")
  
	n = dim(r_data)[1]
	p = dim(r_data)[2]
	if (as.double(n) * (p + 1) > .Machine$integer.max)
	    stop("'r_data' is too large to transfer")
	label = colnames(r_data)
	if (is.null(label)) label = seq_len(p)
	data = matrix(0L, nrow = n, ncol = p + 1L, dimnames = list(NULL, c(label, "ferq")))
	if (n == 0L) return(data)
	size_unique_data = 0
	
	result = .C("transfer_data",
				 as.integer(r_data),
				 data = as.integer(data),
				 as.integer(n),
				 as.integer(p),
				 size_unique_data = as.integer(size_unique_data),
				 PACKAGE = "BDgraph")
	
	data[] = result$data
	data[seq_len(result$size_unique_data), , drop = FALSE]
}
  
## - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

