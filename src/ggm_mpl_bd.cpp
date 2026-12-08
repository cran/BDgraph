// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
//    Copyright (C) 2012 - 2022  Reza Mohammadi                                |
//                                                                             |
//    This file is part of BDgraph package.                                    |
//                                                                             |
//    BDgraph is free software: you can redistribute it and/or modify it under |
//    the terms of the GNU General Public License as published by the Free     |
//    Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>.|
//                                                                             |
//    Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                          |
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

#include "matrix.h"
#include "mpl_sampler.h"

#include <cstring>
extern "C" {
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing the Marginal pseudo-likelihood
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_mpl(int *node, int mb_node[], int *size_node, double *log_mpl_node, double S[],
              double S_mb_node[], int *n, int *p)
{
	const int degree = *size_node;
	const double variance = S[*node * (*p + 1)];
	if (!(variance > 0.0) || !std::isfinite(variance))
	{
		*log_mpl_node = R_NegInf;
		return;
	}
	double log_variance_ratio = 0.0;
	if (degree > 0)
	{
		// The last Cholesky pivot is the square root of the conditional variance.
		int family_size = degree + 1;
		mb_node[degree] = *node;
		sub_matrix_upper(S, S_mb_node, mb_node, &family_size, p);
		char upper = 'U';
		int info;
		F77_NAME(dpotrf)(&upper, &family_size, S_mb_node, &family_size, &info FCONE);
		if (info != 0)
		{
			*log_mpl_node = R_NegInf;
			return;
		}

		// Roundoff can give an exactly singular family a tiny positive pivot.
		// Compare each pivot to its own variable's scale.
		const double tolerance = std::sqrt(family_size * std::numeric_limits<double>::epsilon());
		double relative_pivot = 0.0;
		for (int i = 0; i < family_size; ++i)
		{
			const double diagonal = S[mb_node[i] * (*p + 1)];
			relative_pivot = S_mb_node[i * (family_size + 1)] / std::sqrt(diagonal);
			if (!(relative_pivot > tolerance) || !std::isfinite(relative_pivot))
			{
				*log_mpl_node = R_NegInf;
				return;
			}
		}
		// Remove the marginal-variance term, which is constant across graphs.
		log_variance_ratio = 2.0 * std::log(relative_pivot);
	}
	const double sample_size = *n;
	*log_mpl_node = lgammafn(0.5 * (sample_size + degree)) - lgammafn(0.5 * (degree + 1))
	                - degree * std::log(sample_size) - 0.5 * (sample_size - 1.0) * log_variance_ratio;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing birth-death rates for all the possible edges for ggm_mpl method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void rates_ggm_mpl(double rates[], double log_ratio_g_prior[], double curr_log_mpl[], int G[], 
        int index_row[], int index_col[], int *sub_qp, int size_node[], double S[], int *n, int *p,
        const int *changed_nodes = nullptr)
{
	int dim = *p;

	#pragma omp parallel
	{
		int i, j, ij, t, nodexdim, count_mb, size_node_i_new, size_node_j_new;
		double log_mpl_i_new, log_mpl_j_new, log_rate_ij;
		
		int *mb_node_i_new = new int[ dim ];           // For dynamic memory used
		int *mb_node_j_new = new int[ dim ];           // For dynamic memory used
		double *S_mb_node  = new double[ dim * dim ];  // For dynamic memory used
		
		#pragma omp for
		for(int counter = 0; counter < *sub_qp; counter++)
		{
			i  = index_row[ counter ];
			j  = index_col[ counter ];
			ij = j * dim + i;

			if (changed_nodes && !changed_nodes[i] && !changed_nodes[j])
				continue;

			if(G[ ij ])
			{ 
				size_node_i_new = size_node[ i ] - 1; 
				size_node_j_new = size_node[ j ] - 1; 

				if(size_node_i_new > 0)
				{	
					nodexdim = i * dim;
					count_mb = 0; 
					for(t = 0; t < dim; t++) 
						if(G[ nodexdim + t ] and t != j) mb_node_i_new[ count_mb++ ] = t;
				}	
				
				if(size_node_j_new > 0)
				{						
					nodexdim = j * dim;
					count_mb = 0; 
					for(t = 0; t < dim; t++) 
						if(G[ nodexdim + t ] and t != i) mb_node_j_new[ count_mb++ ] = t;
				}	
			}else{ 
				size_node_i_new = size_node[ i ] + 1; 
				size_node_j_new = size_node[ j ] + 1; 

				nodexdim = i * dim;
				count_mb = 0; 
				for(t = 0; t < dim; t++) 
					if(G[ nodexdim + t ] or t == j) mb_node_i_new[ count_mb++ ] = t;

				nodexdim = j * dim;
				count_mb = 0; 
				for(t = 0; t < dim; t++) 
					if(G[ nodexdim + t ] or t == i) mb_node_j_new[ count_mb++ ] = t;
			}

			log_mpl(&i, mb_node_i_new, &size_node_i_new, &log_mpl_i_new, S, S_mb_node, n, &dim);		
			log_mpl(&j, mb_node_j_new, &size_node_j_new, &log_mpl_j_new, S, S_mb_node, n, &dim);		
																		
			log_rate_ij = log_mpl_i_new + log_mpl_j_new - curr_log_mpl[ i ] - curr_log_mpl[ j ];
			log_rate_ij = (G[ ij ]) ? log_rate_ij - log_ratio_g_prior[ ij ] : log_rate_ij + log_ratio_g_prior[ ij ];
			
			rates[ counter ] = std::min(log_rate_ij, 0.0);
		}
		
		delete[] mb_node_i_new;
		delete[] mb_node_j_new;
		delete[] S_mb_node;
	}	
}			
     
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing birth-death rates for all adjacent edges for ggm_mpl method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void local_rates_ggm_mpl(double rates[], double log_ratio_g_prior[], int *selected_edge_i, int *selected_edge_j, 
            double curr_log_mpl[], int G[], int index_row[], int index_col[], int *sub_qp, 
            int size_node[], double S[], int *n, int *p)
{
	int dim = *p;

	#pragma omp parallel
	{
		int i, j, ij, t, nodexdim, count_mb, size_node_i_new, size_node_j_new;
		double log_mpl_i_new, log_mpl_j_new, log_rate_ij;
		
		int *mb_node_i_new = new int[ dim ];           // For dynamic memory used
		int *mb_node_j_new = new int[ dim ];           // For dynamic memory used
		double *S_mb_node  = new double[ dim * dim ];  // For dynamic memory used

		#pragma omp for
		for(int counter = 0; counter < *sub_qp; counter++)
		{
			i  = index_row[ counter ];
			j  = index_col[ counter ];
			ij = j * dim + i;

			if((i == *selected_edge_i) or (i == *selected_edge_j) or (j == *selected_edge_i) or (j == *selected_edge_j))
			{
				
				if(G[ ij ])
				{ 
					size_node_i_new = size_node[ i ] - 1; 
					size_node_j_new = size_node[ j ] - 1; 

					if(size_node_i_new > 0)
					{	
						nodexdim = i * dim;
						count_mb = 0; 
						for(t = 0; t < dim; t++) 
							if(G[ nodexdim + t ] and t != j) mb_node_i_new[ count_mb++ ] = t;
					}	
					
					if(size_node_j_new > 0)
					{						
						nodexdim = j * dim;
						count_mb = 0; 
						for(t = 0; t < dim; t++) 
							if(G[ nodexdim + t ] and t != i) mb_node_j_new[ count_mb++ ] = t;
					}	
				}else{ 
					size_node_i_new = size_node[ i ] + 1; 
					size_node_j_new = size_node[ j ] + 1; 

					nodexdim = i * dim;
					count_mb = 0; 
					for(t = 0; t < dim; t++) 
						if(G[ nodexdim + t ] or t == j) mb_node_i_new[ count_mb++ ] = t;

					nodexdim = j * dim;
					count_mb = 0; 
					for(t = 0; t < dim; t++) 
						if(G[ nodexdim + t ] or t == i) mb_node_j_new[ count_mb++ ] = t;
				}
				
				log_mpl(&i, mb_node_i_new, &size_node_i_new, &log_mpl_i_new, S, S_mb_node, n, &dim);		
				log_mpl(&j, mb_node_j_new, &size_node_j_new, &log_mpl_j_new, S, S_mb_node, n, &dim);		
				
				log_rate_ij = log_mpl_i_new + log_mpl_j_new - curr_log_mpl[ i ] - curr_log_mpl[ j ];
				log_rate_ij = (G[ ij ]) ? log_rate_ij - log_ratio_g_prior[ ij ] : log_rate_ij + log_ratio_g_prior[ ij ];
				
				rates[ counter ] = std::min(log_rate_ij, 0.0);
			}
		}
		
		delete[] mb_node_i_new;
		delete[] mb_node_j_new;
		delete[] S_mb_node;
	}	
}		

// Apply the selected flips and refresh the local scores after all flips.
static int update_ggm_mpl_batch(int selected_count, const vector<int> &selected_edges,
                                const vector<int> &index_row, const vector<int> &index_col,
                                int G[], vector<int> &size_node, vector<int> &changed_nodes,
                                vector<double> &curr_log_mpl, vector<int> &mb_node,
                                vector<double> &S, vector<double> &S_mb_node, int n, int dim)
{
	auto flip_edge = [&](int edge) {
		const int i = index_row[selected_edges[edge]];
		const int j = index_col[selected_edges[edge]];
		const int ij = j * dim + i;
		G[ij] = G[i * dim + j] = 1 - G[ij];
		const int change = G[ij] ? 1 : -1;
		size_node[i] += change;
		size_node[j] += change;
		changed_nodes[i] = changed_nodes[j] = 1;
	};
	auto refresh_scores = [&]() {
		bool valid = true;
		for (int node = 0; node < dim; ++node)
		{
			if (!changed_nodes[node])
				continue;
			int count = 0;
			for (int neighbor = 0; neighbor < dim; ++neighbor)
				if (G[node * dim + neighbor])
					mb_node[count++] = neighbor;
			log_mpl(&node, mb_node.data(), &size_node[node], &curr_log_mpl[node],
			        S.data(), S_mb_node.data(), &n, &dim);
			valid &= std::isfinite(curr_log_mpl[node]);
		}
		return valid;
	};

	std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
	for (int edge = 0; edge < selected_count; ++edge)
		flip_edge(edge);
	if (refresh_scores())
		return selected_count;

	// Individually valid births can jointly create a singular local model.
	// Keep the first draw, whose local score was checked during selection.
	for (int edge = 1; edge < selected_count; ++edge)
		flip_edge(edge);
	if (!refresh_scores())
	{
		PutRNGstate();
		Rf_error("Could not update Gaussian marginal pseudo-likelihood scores");
	}
	return 1;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_bdmcmc_mpl_ma(int *iter, int *burnin, int G[], double g_prior[], 
                        double S[], int *n, int *p, double p_links[] , int *print)
                        // double *sum_weights,	double *time_init, double *time_all_iterations, double *time_end)		
{
	validate_mpl_iterations(*iter, *burnin);
	//auto start = std::chrono::high_resolution_clock::now();
	
	int print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;
	
	//double sum_weights_C = sum_weights[0];
	//double time_init_C = time_init[0];
	//double time_all_iterations_C = time_all_iterations[0];
	//double time_end_C = time_end[0];
	
	vector<double> p_links_Cpp(pxp, 0.0); 
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	// Counting size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}
	
	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}
	
	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }

	// For finding the index of rates 
	int qp = dim * (dim - 1) / 2;
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
		for(i = 0; i < j; i++)
		{
  		  ij = j * dim + i;
  		  if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
		    {
      			index_row[ counter ] = i;
      			index_col[ counter ] = j;
      			counter++;
    		}
		}
	int sub_qp = counter;
	
	// calculating all the birth and death rates 
	vector<double> rates(sub_qp);
	rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);

	//auto stop = std::chrono::high_resolution_clock::now();
	//auto duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_init_C = duration.count();

// - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - |
	//start = std::chrono::high_resolution_clock::now();
	
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  						
		// Selecting an edge based on birth and death rates
		const int selected_count = select_mpl_edges(rates, 1, &index_selected_edge, log_weight);
		
		// - - - Saving result- - - - - - - - - - - - - - - - - - - - - //
		if(i_mcmc >= burn_in)
		{
			record_mpl_links(log_weight, log_scale, sum_weights, G, p_links_Cpp);
		} 

// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
		if (selected_count == 0)
			continue;
		selected_edge_i = index_row[index_selected_edge];
		selected_edge_j = index_col[index_selected_edge];

		// Updating G (graph) based on selected edge
		selected_edge_ij      = selected_edge_j * dim + selected_edge_i;
		G[ selected_edge_ij ] = 1 - G[ selected_edge_ij ];
		G[ selected_edge_i * dim + selected_edge_j ] = G[ selected_edge_ij ];

		if(G[ selected_edge_ij ])
		{ 
			++size_node[ selected_edge_i ]; 
			++size_node[ selected_edge_j ]; 
		}else{
			--size_node[ selected_edge_i ]; 
			--size_node[ selected_edge_j ]; 
		}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		log_mpl(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], &copyS[0], &S_mb_node[0], &copy_n, &dim);

		// Calculating local birth and death rates 				
		
		local_rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);
		
		
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();

	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_all_iterations_C = duration.count();

// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	//start = std::chrono::high_resolution_clock::now();
	
	#pragma omp parallel for
	for(i = 0; i < pxp; i++)
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
	
	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
    //time_end_C = duration.count();
	
	//sum_weights[0] = sum_weights_C;
	//time_init[0] = time_init_C;
	//time_all_iterations[0] = time_all_iterations_C;
	//time_end[0] = time_end_C;
}       


// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_bdmcmc_mpl_map_scaled(int *iter, int *burnin, int G[], double g_prior[], 
                         double S[], int *n, int *p, int all_graphs[], double all_weights[], 
			             char *sample_graphs[], double graph_weights[], int *size_sample_g , 
			             int *print,
			             double *log_weight_scale, double log_all_weights[])
						 // double *time_init, double *time_all_iterations, double *time_end)		 
{
	validate_mpl_iterations(*iter, *burnin);
	//auto start = std::chrono::high_resolution_clock::now();

	int print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = 0;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double log_weight;
	bool this_one;

	//double time_init_C = time_init[0];
	//double time_all_iterations_C = time_all_iterations[0];
	//double time_end_C = time_end[0];

	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
	
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	int qp = dim * (dim - 1) / 2;
	vector<char> char_g(qp);              // char string_g[pp];

	// Counting size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}
	
	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of rates 
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
  	      ij = j * dim + i;
  	      if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
  	      {
	            index_row[ counter ] = i;
	            index_col[ counter ] = j;
	            counter++;
	        }
	    }
    int sub_qp = counter;
	vector<double> rates(sub_qp);
	
	// calculating all the birth and death rates 
	rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);

	//auto stop = std::chrono::high_resolution_clock::now();
	//auto duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_init_C = duration.count();
	

// - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - |
	//start = std::chrono::high_resolution_clock::now();
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  						
		// Selecting an edge based on birth and death rates
		const int selected_count = select_mpl_edges(rates, 1, &index_selected_edge, log_weight);

// - - - Saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

		if(i_mcmc >= burn_in)
		{
			counter = 0;	
			for(j = 1; j < dim; j++)
				for(i = 0; i < j; i++)
					char_g[ counter++ ] = G[ j * dim + i ] + '0'; 

			string_g = string(char_g.begin(), char_g.end());	
			all_weights[ count_all_g ] = log_weight;
			
			this_one = false;
			for(i = 0; i < size_sample_graph; i++)
				if(sample_graphs_C[ i ] == string_g)
				{
					all_graphs[ count_all_g ] = i;
					this_one = true;
					break;
				} 
			
			if(!this_one || size_sample_graph == 0)
			{
				sample_graphs_C[ size_sample_graph ] = string_g;
				all_graphs[ count_all_g ]            = size_sample_graph; 
				size_sample_graph++;				
			}
			
			count_all_g++; 
		} 
// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
		if (selected_count == 0)
			continue;
		selected_edge_i = index_row[index_selected_edge];
		selected_edge_j = index_col[index_selected_edge];
			
		// Updating G (graph) based on selected edge
		selected_edge_ij      = selected_edge_j * dim + selected_edge_i;
		G[ selected_edge_ij ] = 1 - G[ selected_edge_ij ];
		G[ selected_edge_i * dim + selected_edge_j ] = G[ selected_edge_ij ];

		if(G[ selected_edge_ij ])
		{ 
			++size_node[ selected_edge_i ]; 
			++size_node[ selected_edge_j ]; 
		}else{
			--size_node[ selected_edge_i ]; 
			--size_node[ selected_edge_j ]; 
		}
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		log_mpl(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], &copyS[0], &S_mb_node[0], &copy_n, &dim);
	
		// Calculating local birth and death rates 				
		local_rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);
		
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 

	PutRNGstate();
	
	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_all_iterations_C = duration.count();

// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	//start = std::chrono::high_resolution_clock::now();
	
	#pragma omp parallel for
	for(i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
	
	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
    //time_end_C = duration.count();

	//time_init[0] = time_init_C;
	//time_all_iterations[0] = time_all_iterations_C;
	//time_end[0] = time_end_C;
}

void ggm_bdmcmc_mpl_map(int *iter, int *burnin, int G[], double g_prior[], 
                         double S[], int *n, int *p, int all_graphs[], double all_weights[], 
			             char *sample_graphs[], double graph_weights[], int *size_sample_g , 
			             int *print)
{
	double scale;
	ggm_bdmcmc_mpl_map_scaled(iter, burnin, G, g_prior, S, n, p, all_graphs, all_weights, sample_graphs,
	                          graph_weights, size_sample_g, print, &scale, nullptr);
}
        
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Multiple birth-death MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_bdmcmc_mpl_ma_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
                        double S[], int *n, int *p, double p_links[], int *multi_update, int *print) 
						// double *sum_weights, double *time_init, double *time_all_iterations, double *time_end)		
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	//auto start = std::chrono::high_resolution_clock::now();

	int print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n;
	int multi_update_C = *multi_update;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;
	
	// double sum_weights_C = sum_weights[0];
	// double time_init_C = time_init[0];
	// double time_all_iterations_C = time_all_iterations[0];
	// double time_end_C = time_end[0];
	
	vector<double> p_links_Cpp(pxp, 0.0); 
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	// Count size of nodes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}

	// Caclulating the log_likelihood for all nodes in the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of rates 
	int qp = dim * (dim - 1) / 2;
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
  	      ij = j * dim + i;
  	      if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
  	      {
	            index_row[ counter ] = i;
	            index_col[ counter ] = j;
	            counter++;
	        }
	    }
    int sub_qp = counter;
	vector<double> rates(sub_qp);

	int size_index = 1;
	vector<int> changed_nodes(dim);
	vector<int> index_selected_edges(std::min(multi_update_C, sub_qp));

	// calculating all the birth and death rates 
	rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);

	//end time and save differencce
	//auto stop = std::chrono::high_resolution_clock::now();
	//auto duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_init_C = duration.count();


// - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - |
	//start = std::chrono::high_resolution_clock::now();
	
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 				
		// Selecting multiple edges based on birth and death rates
		const int target = mpl_batch_target(i_mcmc, iteration, burn_in, std::min(multi_update_C, sub_qp));
		const int selected_count = select_mpl_edges(rates, target, index_selected_edges.data(), log_weight);
		size_index = std::max(1, selected_count);


// - - - Saving result- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
		if(i_mcmc >= burn_in)
		{
			
			record_mpl_links(log_weight, log_scale, sum_weights, G, p_links_Cpp);

		} 

// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
		if (selected_count == 0)
		{
			report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
			continue;
		}

		size_index = update_ggm_mpl_batch(selected_count, index_selected_edges, index_row,
		                                  index_col, G, size_node, changed_nodes, curr_log_mpl,
		                                  mb_node, copyS, S_mb_node, copy_n, dim);
		rates_ggm_mpl(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, index_row.data(),
		              index_col.data(), &sub_qp, size_node.data(), copyS.data(), &copy_n, &dim,
		              changed_nodes.data());

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();

	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_all_iterations_C = duration.count();

// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
	
	//start = std::chrono::high_resolution_clock::now();
	
	#pragma omp parallel for
	for(i = 0; i < pxp; i++) 
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
	
	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
    //time_end_C = duration.count();
    
	//sum_weights[0] = sum_weights;
	
	//time_init[0] = time_init_C;
	//time_all_iterations[0] = time_all_iterations_C;
	//time_end[0] = time_end_C;
	
}
    
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Multiple birth-death MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_bdmcmc_mpl_map_multi_update_scaled(int *iter, int *burnin, int G[], double g_prior[], 
                double S[], int *n, int *p, int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
                int *multi_update , int *print,
                double *log_weight_scale, double log_all_weights[]) //,double *time_init, double *time_all_iterations, double *time_end)		 		
						 
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	//auto start = std::chrono::high_resolution_clock::now();
	
	int print_c = *print, multi_update_C = *multi_update;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = *counter_all_g;
	int size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double log_weight;
	bool this_one;

	//double time_init_C = time_init[0];
	//double time_all_iterations_C = time_all_iterations[0];
	//double time_end_C = time_end[0];

	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
	
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	int qp = dim * (dim - 1) / 2;
	vector<char> char_g(qp);              // char string_g[pp];

	// Counting size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}
	
	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of rates 
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
  	      ij = j * dim + i;
  	      if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
  	      {
	            index_row[ counter ] = i;
	            index_col[ counter ] = j;
	            counter++;
	        }
	    }
    int sub_qp = counter;
	vector<double> rates(sub_qp);

	int size_index = 1;
	vector<int> changed_nodes(dim);
	vector<int> index_selected_edges(std::min(multi_update_C, sub_qp));
	
	// calculating all the birth and death rates 
	rates_ggm_mpl(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, &index_row[0], &index_col[0], &sub_qp, &size_node[0], &copyS[0], &copy_n, &dim);

	//auto stop = std::chrono::high_resolution_clock::now();
	//auto duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_init_C = duration.count();


// - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - |
	//start = std::chrono::high_resolution_clock::now();
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 						
		// Selecting multiple edges based on birth and death rates
		const int target = mpl_batch_target(i_mcmc, iteration, burn_in, std::min(multi_update_C, sub_qp));
		const int selected_count = select_mpl_edges(rates, target, index_selected_edges.data(), log_weight);
		size_index = std::max(1, selected_count);


// - - - Saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		if(i_mcmc >= burn_in)
		{
			counter = 0;	
			for(j = 1; j < dim; j++)
				for(i = 0; i < j; i++)
					char_g[ counter++ ] = G[ j * dim + i ] + '0'; 

			string_g = string(char_g.begin(), char_g.end());	
			all_weights[ count_all_g ] = log_weight;
			
			this_one = false;
			for(i = 0; i < size_sample_graph; i++)
				if(sample_graphs_C[ i ] == string_g)
				{
					all_graphs[ count_all_g ] = i;
					this_one = true;
					break;
				} 
			
			if(!this_one || size_sample_graph == 0)
			{
				sample_graphs_C[ size_sample_graph ] = string_g;
				all_graphs[ count_all_g ]            = size_sample_graph; 
				size_sample_graph++;				
			}

			count_all_g++; 
		} 
// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
		if (selected_count == 0)
		{
			report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
			continue;
		}

		size_index = update_ggm_mpl_batch(selected_count, index_selected_edges, index_row,
		                                  index_col, G, size_node, changed_nodes, curr_log_mpl,
		                                  mb_node, copyS, S_mb_node, copy_n, dim);
		rates_ggm_mpl(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, index_row.data(),
		              index_col.data(), &sub_qp, size_node.data(), copyS.data(), &copy_n, &dim,
		              changed_nodes.data());

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();
	
	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_all_iterations_C = duration.count();

// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	//start = std::chrono::high_resolution_clock::now();
	#pragma omp parallel for
	for(i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
	*counter_all_g = count_all_g;		

	//stop = std::chrono::high_resolution_clock::now();
    //duration = duration_cast<std::chrono::microseconds>(stop - start);
	//time_end_C = duration.count();

	//time_init[0] = time_init_C;
	//time_all_iterations[0] = time_all_iterations_C;
	//time_end[0] = time_end_C;
}

void ggm_bdmcmc_mpl_map_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
                double S[], int *n, int *p, int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
                int *multi_update , int *print)
{
	double scale;
	ggm_bdmcmc_mpl_map_multi_update_scaled(iter, burnin, G, g_prior, S, n, p, all_graphs, all_weights,
	                                       sample_graphs, graph_weights, size_sample_g, counter_all_g,
	                                       multi_update, print, &scale, nullptr);
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing alpha (probability of acceptness) in RJ-MCMC algorithm for ggm_mpl method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_alpha_rjmcmc_ggm_mpl(double *log_alpha_ij, double log_ratio_g_prior[], int *i, int *j, 
                        double curr_log_mpl[], int G[], int size_node[], double S[], int *n, int *p)
{
	int t, nodexdim, dim = *p, count_mb, size_node_i_new, size_node_j_new;
	double log_mpl_i_new, log_mpl_j_new;

	vector<int> mb_node_i_new(dim);       // For dynamic memory used
	vector<int> mb_node_j_new(dim);       // For dynamic memory used
	vector<double> S_mb_node(dim * dim);  // For dynamic memory used
	
	int ij = *j * dim + *i;
	if(G[ ij ])
	{ 
		size_node_i_new = size_node[ *i ] - 1; 
		size_node_j_new = size_node[ *j ] - 1; 

		if(size_node_i_new > 0)
		{	
			nodexdim = *i * dim;
			count_mb = 0; 
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ] and t != *j) mb_node_i_new[ count_mb++ ] = t;
		}	
		
		if(size_node_j_new > 0)
		{						
			nodexdim = *j * dim;
			count_mb = 0; 
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ] and t != *i) mb_node_j_new[ count_mb++ ] = t;
		}	
	}else{ 
		size_node_i_new = size_node[ *i ] + 1; 
		size_node_j_new = size_node[ *j ] + 1; 

		nodexdim = *i * dim;
		count_mb = 0; 
		for(t = 0; t < dim; t++) 
			if(G[ nodexdim + t ] or t == *j) mb_node_i_new[ count_mb++ ] = t;

		nodexdim = *j * dim;
		count_mb = 0; 
		for(t = 0; t < dim; t++) 
			if(G[ nodexdim + t ] or t == *i) mb_node_j_new[ count_mb++ ] = t;
	}

	log_mpl(i, &mb_node_i_new[0], &size_node_i_new, &log_mpl_i_new, S, &S_mb_node[0], n, &dim);		
	log_mpl(j, &mb_node_j_new[0], &size_node_j_new, &log_mpl_j_new, S, &S_mb_node[0], n, &dim);		
																
	*log_alpha_ij = log_mpl_i_new + log_mpl_j_new - curr_log_mpl[ *i ] - curr_log_mpl[ *j ];
	*log_alpha_ij = (G[ ij ]) ? *log_alpha_ij - log_ratio_g_prior[ ij ] : *log_alpha_ij + log_ratio_g_prior[ ij ];
}			
     
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Reversible Jump MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_rjmcmc_mpl_ma(int *iter, int *burnin, int G[], double g_prior[], 
                        double S[], int *n, int *p, double p_links[] , int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n;
	int selected_edge, selected_edge_i, selected_edge_j;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double log_alpha_ij;
	
	vector<double> p_links_Cpp(pxp, 0.0); 
	
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	// Counting size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}
	
	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of rates 
	int qp = dim * (dim - 1) / 2;
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
  	      ij = j * dim + i;
  	      if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
  	      {
	            index_row[ counter ] = i;
	            index_col[ counter ] = j;
	            counter++;
	        }
	    }
    int sub_qp = counter;
	if (sub_qp == 0)
		Rf_error("No movable edges in the marginal pseudo-likelihood graph");

// - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: selecting edge and calculating alpha - - - - - - - - - - - - - - - - - - - - - - -|		
		// Randomly selecting one edge: NOTE qp = p * ( p - 1 ) / 2 
		selected_edge   = static_cast<int>(unif_rand() * sub_qp);
		selected_edge_i = index_row[ selected_edge ];
		selected_edge_j = index_col[ selected_edge ];

// - - - STEP 1: calculating log_alpha_ij - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|		

		log_alpha_rjmcmc_ggm_mpl(&log_alpha_ij, &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &size_node[0], &copyS[0], &copy_n, &dim);
		
// - - - End of calculating log_alpha_ij - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |		
		  		
		// Selecting an edge and updating G (graph)
		if(log(static_cast<double>(unif_rand())) < log_alpha_ij)
		{
			ij    = selected_edge_j * dim + selected_edge_i;
			G[ ij ] = 1 - G[ ij ];
			G[ selected_edge_i * dim + selected_edge_j ] = G[ ij ];

			if(G[ ij ])
			{ 
				++size_node[ selected_edge_i ]; 
				++size_node[ selected_edge_j ]; 
			}else{
				--size_node[ selected_edge_i ]; 
				--size_node[ selected_edge_j ]; 
			}
		}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		//curr_log_mpl[ i ] = log_mpl( node = i, mb_node = which( G[ i, ] == 1 ), size_node = sum( G[ i, ] ), S = S, n = n, p = p, alpha_ijl = alpha_ijl )
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		//log_mpl_dis( &size_node[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, &mb_node[0], alpha_ijl, &curr_log_mpl[ selected_edge_i ], &selected_edge_i, &copy_n, &dim );	
		log_mpl(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		
		//curr_log_mpl[ j ] = log_mpl( node = j, mb_node = which( G[ j, ] == 1 ), size_node = sum( G[ j, ] ), S = S, n = n, p = p, alpha_ijl = alpha_ijl )
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		//log_mpl_dis( &size_node[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, &mb_node[0], alpha_ijl, &curr_log_mpl[ selected_edge_j ], &selected_edge_j, &copy_n, &dim );	
		log_mpl(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], &copyS[0], &S_mb_node[0], &copy_n, &dim);

// - - - Saving result- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
		if(i_mcmc >= burn_in)
			for(i = 0; i < pxp ; i++)
				p_links_Cpp[ i ] += G[ i ];
// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
		
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	memcpy(&p_links[0], &p_links_Cpp[0], sizeof(double) * pxp);    
}
       
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Reversible Jump MCMC for Gaussian Graphical models with marginal pseudo-likelihood  
// for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void ggm_rjmcmc_mpl_map(int *iter, int *burnin, int G[], double g_prior[], double S[], 
                int *n, int *p, int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g , int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = 0;
	int selected_edge, selected_edge_i, selected_edge_j, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double log_alpha_ij;
	bool this_one;

	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
	
	vector<double> copyS(pxp); 
	memcpy(&copyS[0], S, sizeof(double) * pxp);

	int qp = dim * (dim - 1) / 2;
	vector<char> char_g(qp);              // char string_g[pp];

	// Counting size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}
	
	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);
	vector<double> S_mb_node(pxp);     // For dynamic memory used
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("The starting Gaussian graph has a singular local scatter matrix");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of rates 
	vector<int>index_row(qp);
	vector<int>index_col(qp);
	counter = 0;
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
  	      ij = j * dim + i;
  	      if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
  	      {
	            index_row[ counter ] = i;
	            index_col[ counter ] = j;
	            counter++;
	        }
	    }
	int sub_qp = counter;
	if (sub_qp == 0)
		Rf_error("No movable edges in the marginal pseudo-likelihood graph");

// - - main loop for RJ-MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - -|
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: selecting edge and calculating alpha - - - - - - - - - - - - - - - - - - - - - - -|		
		// Randomly selecting one edge: NOTE qp = p * ( p - 1 ) / 2 
		selected_edge   = static_cast<int>(unif_rand() * sub_qp);
		selected_edge_i = index_row[ selected_edge ];
		selected_edge_j = index_col[ selected_edge ];

// - - - STEP 1: calculating log_alpha_ij - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|		

		log_alpha_rjmcmc_ggm_mpl(&log_alpha_ij, &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &size_node[0], &copyS[0], &copy_n, &dim);
		
// - - - End of calculating log_alpha_ij - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |		
		  		
		// Selecting an edge and updating G (graph)
		if(log(static_cast<double>(unif_rand())) < log_alpha_ij)
		{
			ij      = selected_edge_j * dim + selected_edge_i;
			G[ ij ] = 1 - G[ ij ];
			G[selected_edge_i * dim + selected_edge_j] = G[ ij ];

			if(G[ ij ])
			{ 
				++size_node[ selected_edge_i ]; 
				++size_node[ selected_edge_j ]; 
			}else{
				--size_node[ selected_edge_i ]; 
				--size_node[ selected_edge_j ]; 
			}
		}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		//curr_log_mpl[ i ] = log_mpl( node = i, mb_node = which( G[ i, ] == 1 ), size_node = sum( G[ i, ] ), S = S, n = n, p = p, alpha_ijl = alpha_ijl )
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		//log_mpl_dis( &size_node[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, &mb_node[0], alpha_ijl, &curr_log_mpl[ selected_edge_i ], &selected_edge_i, &copy_n, &dim );	
		log_mpl(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], &copyS[0], &S_mb_node[0], &copy_n, &dim);
		
		//curr_log_mpl[ j ] = log_mpl( node = j, mb_node = which( G[ j, ] == 1 ), size_node = sum( G[ j, ] ), S = S, n = n, p = p, alpha_ijl = alpha_ijl )
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		//log_mpl_dis( &size_node[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, &mb_node[0], alpha_ijl, &curr_log_mpl[ selected_edge_j ], &selected_edge_j, &copy_n, &dim );	
		log_mpl(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], &copyS[0], &S_mb_node[0], &copy_n, &dim);

// - - - Saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
		if(i_mcmc >= burn_in)
		{
			counter = 0;	
			for(j = 1; j < dim; j++)
				for(i = 0; i < j; i++)
					char_g[ counter++ ] = G[ j * dim + i ] + '0'; 

			string_g = string(char_g.begin(), char_g.end());	
			
			this_one = false;
			for(i = 0; i < size_sample_graph; i++)
				if(sample_graphs_C[ i ] == string_g)
				{
					graph_weights[ i ]++;           // += all_weights[count_all_g];
					all_graphs[ count_all_g ] = i;
					this_one = true;
					break;
				} 
			
			if(!this_one || size_sample_graph == 0)
			{
				sample_graphs_C[ size_sample_graph ] = string_g;
				graph_weights[ size_sample_graph ]   = all_weights[ count_all_g ];
				all_graphs[ count_all_g ]            = size_sample_graph; 
				size_sample_graph++;				
			}
			
			count_all_g++; 
		} 
// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|	
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*size_sample_g = size_sample_graph;
}
                 
} // End of exturn "C"
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
