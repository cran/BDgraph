// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
//    Copyright (C) 2012 - 2025  Reza Mohammadi                                |
//                                                                             |
//    This file is part of BDgraph package.                                    |
//                                                                             |
//   BDgraph is a free software: you can redistribute it and/or modify it      |
//   under the terms of the GNU General Public License as published by the Free|
//   Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>. |
//                                                                             |
//   Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                           |
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

#include "matrix.h"
#include "mpl_sampler.h"

#include <cstring>

#include <map>

extern "C" {
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing the Marginal pseudo-likelihood for BINARY data
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_mpl_binary(int *node, int mb_node[], int *size_node, double *log_mpl_node, 
                  int data[], int freq_data[], int *length_freq_data, 
                  double *alpha_ijl, double *alpha_jl, double *log_alpha_ijl, double *log_alpha_jl, int *n, 
                  int vec_fam_conf_count_0[], int vec_fam_conf_count_1[],
                  vector<vector<unsigned long long int> > &mb_conf, int *size_bit)
{
	int i_hash, counter, i, j, l, size_mb_conf, mb_node_x_lf, node_x_lf = *node * *length_freq_data;
	double sum_lgamma_fam;

	*log_mpl_node = 0.0;
	int fam_conf_count_0 = 0, fam_conf_count_1 = 0;
		   
	switch(*size_node)
	{
		case 0:
			for(i = 0; i < *length_freq_data; i++)
				(data[ node_x_lf + i ] == 0) ? fam_conf_count_0 += freq_data[ i ] : fam_conf_count_1 += freq_data[ i ];
				
			sum_lgamma_fam = lgammafn_sign(fam_conf_count_0 + *alpha_ijl, NULL) + lgammafn_sign(fam_conf_count_1 + *alpha_ijl, NULL);
						   
			*log_mpl_node = sum_lgamma_fam - lgammafn_sign(*n + *alpha_jl, NULL) + *log_alpha_jl - 2 * *log_alpha_ijl;      
			break;
				
		case 1:
			mb_node_x_lf = mb_node[ 0 ] * *length_freq_data; 		

			for(l = 0; l < 2; l++)  // collects the necessary statistics from the data and calculates the score
			{
				fam_conf_count_0 = 0;
				fam_conf_count_1 = 0;
				for(i = 0; i < *length_freq_data; i++)
					if(data[ mb_node_x_lf + i ] == l) 
						(data[ node_x_lf + i ] == 0) ? fam_conf_count_0 += freq_data[ i ] : fam_conf_count_1 += freq_data[ i ];
								
				sum_lgamma_fam = lgammafn_sign(fam_conf_count_0 + *alpha_ijl, NULL) + lgammafn_sign(fam_conf_count_1 + *alpha_ijl, NULL);
		   
				//mb_conf_count = fam_conf_count[0] + fam_conf_count[1];
				*log_mpl_node += sum_lgamma_fam - lgammafn_sign(fam_conf_count_0 + fam_conf_count_1 + *alpha_jl, NULL);     
			}		

			// adding remaining terms 
			*log_mpl_node += 2 * *log_alpha_jl - 4 * *log_alpha_ijl;   
			break;
	
		default:			
			int sz = *size_bit;
			int size_hash = *size_node / sz + 1;
			vector<unsigned long long int> hash_mb(size_hash, 0);			

			// for case i = 0
			for(j = 0; j < *size_node; j++)
			{
				i_hash = j / sz;
				//hash_mb[ i_hash ] |= data[ mb_node[j] * *length_freq_data ] << ( j - i_hash * sz );
				hash_mb[ i_hash ] += (unsigned long long)data[ mb_node[ j ] * *length_freq_data ] << (j - i_hash * sz);
			}
			mb_conf[0] = hash_mb;
			size_mb_conf = 1;

			if(data[ node_x_lf ] == 0) 
			{
				vec_fam_conf_count_0[ 0 ] = freq_data[ 0 ];
				vec_fam_conf_count_1[ 0 ] = 0;
			}else{
				vec_fam_conf_count_1[ 0 ] = freq_data[ 0 ];
				vec_fam_conf_count_0[ 0 ] = 0;
			}

			int sizeof_hash = size_hash * sizeof hash_mb[ 0 ];
			for(i = 1; i < *length_freq_data; i++)
			{
				//vector<unsigned long long int> hash_mb( size_hash, 0 );
				memset(&hash_mb[0], 0, sizeof_hash);
				
				for(j = 0; j < *size_node; j++)
				{
					i_hash = j / sz;
					//hash_mb[ i_hash ] |= data[ mb_node[j] * *length_freq_data + i ] << ( j - i_hash * sz );
					hash_mb[ i_hash ] += (unsigned long long)data[ mb_node[ j ] * *length_freq_data + i ] << (j - i_hash * sz);
				}
				
				//data_mb[i] = hash_mb;
				counter = 1;
				for(j = 0; j < size_mb_conf; j++)
					if(hash_mb == mb_conf[ j ]) 
					{
						(data[ node_x_lf + i ] == 0) ? vec_fam_conf_count_0[ j ] += freq_data[ i ] : vec_fam_conf_count_1[ j ] += freq_data[ i ];
						counter = 0;  
						break;
					}					
				
				if(counter)
				{
					//( data[ node_x_lf + i ] == 0 ) ? vec_fam_conf_count_0[ size_mb_conf ] = freq_data[ i ] : vec_fam_conf_count_1[ size_mb_conf ] = freq_data[ i ];
					if(data[ node_x_lf + i ] == 0) 
					{
						vec_fam_conf_count_0[ size_mb_conf ] = freq_data[ i ];
						vec_fam_conf_count_1[ size_mb_conf ] = 0;
					}else{
						vec_fam_conf_count_1[ size_mb_conf ] = freq_data[ i ];
						vec_fam_conf_count_0[ size_mb_conf ] = 0;
					}
					
					mb_conf[ size_mb_conf++ ] = hash_mb;
				}
			}
						
			for(l = 0; l < size_mb_conf; l++)  // collects the necessary statistics from the data and calculates the score
				*log_mpl_node += lgammafn_sign(vec_fam_conf_count_0[ l ] + *alpha_ijl, NULL) + lgammafn_sign(vec_fam_conf_count_1[ l ] + *alpha_ijl, NULL) - lgammafn_sign(vec_fam_conf_count_0[l] + vec_fam_conf_count_1[l] + *alpha_jl, NULL);     

			// adding remaining terms 
			*log_mpl_node += size_mb_conf * (*log_alpha_jl - 2 * *log_alpha_ijl);   

			break;
	}
}
    	
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Parallel function to compute the Marginal pseudo-likelihood for BINARY data
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_mpl_binary_parallel(int *node, int mb_node[], int *size_node, double *log_mpl_node, 
                  int data[], int freq_data[], int *length_freq_data, 
                  double *alpha_ijl, double *alpha_jl, double *log_alpha_ijl, double *log_alpha_jl, int *n, 
                  vector<vector<unsigned long long int> > &mb_conf, 
                  vector<vector<unsigned long long int> > &data_mb, int *size_bit)
{
	int i, l, size_mb_conf, mb_node_x_lf, node_x_lf = *node * *length_freq_data;
	double sum_lgamma_fam;

	*log_mpl_node = 0.0;
	int fam_conf_count_0 = 0, fam_conf_count_1 = 0;
		   
	switch(*size_node)
	{
		case 0:
			for(i = 0; i < *length_freq_data; i++)
				(data[ node_x_lf + i ] == 0) ? fam_conf_count_0 += freq_data[ i ] : fam_conf_count_1 += freq_data[ i ];
				
			sum_lgamma_fam = lgammafn_sign(fam_conf_count_0 + *alpha_ijl, NULL) + lgammafn_sign(fam_conf_count_1 + *alpha_ijl, NULL);
						   
			*log_mpl_node = sum_lgamma_fam - lgammafn_sign(*n + *alpha_jl, NULL) + *log_alpha_jl - 2 * *log_alpha_ijl;      
			break;
				
		case 1:
			mb_node_x_lf = mb_node[0] * *length_freq_data; 		

			for(l = 0; l < 2; l++)  // collects the necessary statistics from the data and calculates the score
			{
				fam_conf_count_0 = 0;
				fam_conf_count_1 = 0;
				for(i = 0; i < *length_freq_data; i++)
					if(data[ mb_node_x_lf + i ] == l) 
						(data[ node_x_lf + i ] == 0) ? fam_conf_count_0 += freq_data[ i ] : fam_conf_count_1 += freq_data[ i ];
								
				sum_lgamma_fam = lgammafn_sign(fam_conf_count_0 + *alpha_ijl, NULL) + lgammafn_sign(fam_conf_count_1 + *alpha_ijl, NULL);
		   
				//mb_conf_count = fam_conf_count[0] + fam_conf_count[1];
				*log_mpl_node += sum_lgamma_fam - lgammafn_sign(fam_conf_count_0 + fam_conf_count_1 + *alpha_jl, NULL);     
			}		

			// adding remaining terms 
			*log_mpl_node += 2 * *log_alpha_jl - 4 * *log_alpha_ijl;   
			break;
	
		default:			
			int sz = *size_bit;
			int size_hash = *size_node / sz + 1;			

			#pragma omp parallel
			{
				int j, i_hash;
				vector<unsigned long long int> hash_mb(size_hash);
				int sizeof_hash = size_hash * sizeof hash_mb[0];
				
				#pragma omp for
				for(int i = 0; i < *length_freq_data; i++)
				{
					memset(&hash_mb[0], 0, sizeof_hash);
					
					for(j = 0; j < *size_node; j++)
					{
						i_hash = j / sz;
						//hash_mb[ i_hash ] |= data[ mb_node[j] * *length_freq_data + i ] << ( j - i_hash * sz );
						hash_mb[ i_hash ] += (unsigned long long)data[ mb_node[ j ] * *length_freq_data + i ] << (j - i_hash * sz);
					}
					data_mb[ i ] = hash_mb;
				}
			}
			
			mb_conf = data_mb;
			std::sort(mb_conf.begin(), mb_conf.end());
			mb_conf.erase(std::unique(mb_conf.begin(), mb_conf.end()), mb_conf.end());
			size_mb_conf = mb_conf.size();

			for(l = 0; l < size_mb_conf; l++)  // collects the necessary statistics from the data and calculates the score
			{
				fam_conf_count_0 = 0;
				fam_conf_count_1 = 0;
				for(i = 0; i < *length_freq_data; i++)
					if(data_mb[ i ] == mb_conf[ l ]) 
						(data[ node_x_lf + i ] == 0) ? fam_conf_count_0 += freq_data[ i ] : fam_conf_count_1 += freq_data[ i ];
				
				*log_mpl_node += lgammafn_sign(fam_conf_count_0 + *alpha_ijl, NULL) + lgammafn_sign(fam_conf_count_1 + *alpha_ijl, NULL) - lgammafn_sign(fam_conf_count_0 + fam_conf_count_1 + *alpha_jl, NULL);     
			}

			// adding remaining terms 
			*log_mpl_node += size_mb_conf * (*log_alpha_jl - 2 * *log_alpha_ijl);   

			break;
	}
}
    	
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing birth-death rates for dgm_mpl_binary method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void rates_gm_mpl_binary(double rates[], double log_ratio_g_prior[], 
                    double curr_log_mpl[], int G[], double g_prior[], int index_row[], int index_col[], int *sub_qp, 
                    int size_node[], int data[], int freq_data[], int *length_freq_data,
                    double *alpha_ijl, double *alpha_jl, double *log_alpha_ijl, double *log_alpha_jl, 
                    int *n, int *p, const int *changed_nodes = nullptr)
{
	int dim = *p;
	int size_bit = sizeof(unsigned long long int) * CHAR_BIT / 2;

	#pragma omp parallel
	{
		int i, j, t, ij, nodexdim, count_mb, size_node_i_new, size_node_j_new;
		double log_rate, proposed_i, proposed_j;
		
		int *mb_node_i_new = new int[ dim ];          // For dynamic memory used
		int *mb_node_j_new = new int[ dim ];          // For dynamic memory used

		vector<vector<unsigned long long int> > mb_conf(*length_freq_data);		
		vector<int>vec_fam_conf_count_0(*length_freq_data);	
		vector<int>vec_fam_conf_count_1(*length_freq_data);	

		#pragma omp for
		for(int counter = 0; counter < *sub_qp; counter++)
		{
			i  = index_row[ counter ];
			j  = index_col[ counter ];
			ij =  j * dim + i;

			if (changed_nodes && !changed_nodes[i] && !changed_nodes[j])
				continue;
			
			if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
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
    			
    			log_mpl_binary(&i, mb_node_i_new, &size_node_i_new, &proposed_i, data, freq_data, length_freq_data, alpha_ijl, alpha_jl, log_alpha_ijl, log_alpha_jl, n, &vec_fam_conf_count_0[0], &vec_fam_conf_count_1[0], mb_conf, &size_bit);		
    			log_mpl_binary(&j, mb_node_j_new, &size_node_j_new, &proposed_j, data, freq_data, length_freq_data, alpha_ijl, alpha_jl, log_alpha_ijl, log_alpha_jl, n, &vec_fam_conf_count_0[0], &vec_fam_conf_count_1[0], mb_conf, &size_bit);		
    																		
    			log_rate = proposed_i + proposed_j - curr_log_mpl[ i ] - curr_log_mpl[ j ];
    			//log_rate = ( G_ij ) ? log_rate - *log_ratio_g_prior : log_rate + *log_ratio_g_prior;
    			log_rate = (G[ ij ]) ? log_rate - log_ratio_g_prior[ ij ] : log_rate + log_ratio_g_prior[ ij ];
    			
    			rates[ counter ] = std::min(log_rate, 0.0);
			}
		}
		
		delete[] mb_node_i_new;
		delete[] mb_node_j_new;
	}	
}			
      
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for binary data with marginal pseudo-likelihood  
// it is for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_binary_ma(int *iter, int *burnin, int G[], double g_prior[], 
                                int data[], int freq_data[], int *length_f_data, 
                                double *alpha_ijl, int *n, int *p, double p_links[], int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;
  double alpha_jl = 2 * *alpha_ijl;   
	double log_alpha_ijl = lgammafn_sign(*alpha_ijl, NULL);
	double log_alpha_jl  = lgammafn_sign(alpha_jl, NULL);

	vector<double> p_links_Cpp(pxp, 0.0); 
	
	// Counting size of notes
	vector<int>size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}

	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);

	int size_bit = sizeof(unsigned long long int) * CHAR_BIT / 2;
	vector<vector<unsigned long long int> > mb_conf(length_freq_data);		
	vector<vector<unsigned long long int> > data_mb(length_freq_data);		

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_binary_parallel(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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
	vector<int> changed_nodes(dim);
	rates_gm_mpl_binary(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, &dim);
	
// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |

		
		// Selecting an edge based on birth and death rates
		const int selected_count = select_mpl_edges(rates, 1, &index_selected_edge, log_weight);

// - - - Saving result- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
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
		log_mpl_binary_parallel(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_binary_parallel(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);

		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
		rates_gm_mpl_binary(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, g_prior,
		                    index_row.data(), index_col.data(), &sub_qp, size_node.data(), data, freq_data,
		                    &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl,
		                    &copy_n, &dim, changed_nodes.data());
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < pxp; i++)
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
}
       
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for binary data with marginal pseudo-likelihood  
// it is for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_binary_map_scaled(int *iter, int *burnin, int G[], double g_prior[], int data[], 
                int freq_data[], int *length_f_data, double *alpha_ijl, int *n, int *p, 
                int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *print,
                double *log_weight_scale, double log_all_weights[])
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = 0;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	int qp = dim * (dim - 1) / 2;

	double log_weight;
    double alpha_jl      = 2 * *alpha_ijl;   
	double log_alpha_ijl = lgammafn_sign(*alpha_ijl, NULL);
	double log_alpha_jl  = lgammafn_sign(alpha_jl, NULL);
	bool this_one;

	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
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
	
	int size_bit = sizeof(unsigned long long int) * CHAR_BIT / 2;
	vector<vector<unsigned long long int> > mb_conf(length_freq_data);		
	vector<vector<unsigned long long int> > data_mb(length_freq_data);		

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_binary_parallel(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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
	vector<int> changed_nodes(dim);
	rates_gm_mpl_binary(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, &dim);
 
// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |

		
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
		log_mpl_binary_parallel(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
  		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_binary_parallel(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
  		
		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
		rates_gm_mpl_binary(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, g_prior,
		                    index_row.data(), index_col.data(), &sub_qp, size_node.data(), data, freq_data,
		                    &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl,
		                    &copy_n, &dim, changed_nodes.data());
  				
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
}

void dgm_bdmcmc_mpl_binary_map(int *iter, int *burnin, int G[], double g_prior[], int data[], 
                int freq_data[], int *length_f_data, double *alpha_ijl, int *n, int *p, 
                int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *print)
{
	double scale;
	dgm_bdmcmc_mpl_binary_map_scaled(iter, burnin, G, g_prior, data, freq_data, length_f_data, alpha_ijl,
	                                 n, p, all_graphs, all_weights, sample_graphs, graph_weights,
	                                 size_sample_g, print, &scale, nullptr);
}
        
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_binary_ma_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
                int data[], int freq_data[], int *length_f_data, double *alpha_ijl, int *n, int *p, 
                double p_links[], int *multi_update, int *print)
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, multi_update_C = *multi_update;
	int selected_edge_i, selected_edge_j, selected_edge_ij;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;
    double alpha_jl = 2 * *alpha_ijl;   
	double log_alpha_ijl = lgammafn_sign(*alpha_ijl, NULL);
	double log_alpha_jl  = lgammafn_sign(alpha_jl, NULL);

	vector<double> p_links_Cpp(pxp, 0.0); 

	// Count size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}

	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);

	int size_bit = sizeof(unsigned long long int) * CHAR_BIT / 2;
	vector<vector<unsigned long long int> > mb_conf(length_freq_data);		
	vector<vector<unsigned long long int> > data_mb(length_freq_data);		

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_binary_parallel(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

	int size_index = 1;
	vector<int> changed_nodes(dim);
	vector<int> index_selected_edges(std::min(multi_update_C, sub_qp));


	vector<double> rates(sub_qp);
	rates_gm_mpl_binary(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, &dim);

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |

		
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

// - - - Updating graph based on selected edges - - - - - - - - - - - - - - - - - - - - - - - - - -|
		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		for (i = 0; i < selected_count; i++)
		{
			selected_edge_i = index_row[ index_selected_edges[ i ] ];
			selected_edge_j = index_col[ index_selected_edges[ i ] ];
			changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
			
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
		}

		for (int node = 0; node < dim; ++node)
		{
			if (!changed_nodes[node])
				continue;
			count_mb = 0;
			for (int neighbor = 0; neighbor < dim; ++neighbor)
				if (G[node * dim + neighbor])
					mb_node[count_mb++] = neighbor;
			log_mpl_binary_parallel(&node, mb_node.data(), &size_node[node], &curr_log_mpl[node], data, freq_data,
			                        &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl,
			                        &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		}

		rates_gm_mpl_binary(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, g_prior,
		                    index_row.data(), index_col.data(), &sub_qp, size_node.data(), data, freq_data,
		                    &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl,
		                    &copy_n, &dim, changed_nodes.data());

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < pxp; i++) 
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
}
    
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_binary_map_multi_update_scaled(int *iter, int *burnin, int G[], double g_prior[], 
            int data[], int freq_data[], int *length_f_data, double *alpha_ijl, int *n, int *p, 
            int all_graphs[], double all_weights[], 
            char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
            int *multi_update , int *print,
            double *log_weight_scale, double log_all_weights[])
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	int length_freq_data = *length_f_data, print_c = *print, multi_update_C = *multi_update;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = *counter_all_g;
	int selected_edge_i, selected_edge_j, selected_edge_ij, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	
	double log_weight;
    double alpha_jl = 2 * *alpha_ijl;   
	double log_alpha_ijl = lgammafn_sign(*alpha_ijl, NULL);
	double log_alpha_jl  = lgammafn_sign(alpha_jl, NULL);
	bool this_one;

	int qp = dim * (dim - 1) / 2;
	vector<char> char_g(qp);              // char string_g[pp];
	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
	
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
	
	int size_bit = sizeof(unsigned long long int) * CHAR_BIT / 2;
	vector<vector<unsigned long long int> > mb_conf(length_freq_data);		
	vector<vector<unsigned long long int> > data_mb(length_freq_data);		

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_binary_parallel(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

	int size_index = 1;
	vector<int> changed_nodes(dim);
	vector<int> index_selected_edges(std::min(multi_update_C, sub_qp));


	vector<double> rates(sub_qp);
	rates_gm_mpl_binary(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl, &copy_n, &dim);

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |

		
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
			
// - -  Updating graph based on selected edges - - - - - - - - - - - - - - - - - - - - - - - - - - |
		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		for (i = 0; i < selected_count; i++)
		{
			selected_edge_i = index_row[ index_selected_edges[ i ] ];
			selected_edge_j = index_col[ index_selected_edges[ i ] ];
			changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
			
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
		}

		for (int node = 0; node < dim; ++node)
		{
			if (!changed_nodes[node])
				continue;
			count_mb = 0;
			for (int neighbor = 0; neighbor < dim; ++neighbor)
				if (G[node * dim + neighbor])
					mb_node[count_mb++] = neighbor;
			log_mpl_binary_parallel(&node, mb_node.data(), &size_node[node], &curr_log_mpl[node], data, freq_data,
			                        &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl,
			                        &log_alpha_jl, &copy_n, mb_conf, data_mb, &size_bit);
		}

		rates_gm_mpl_binary(rates.data(), log_ratio_g_prior.data(), curr_log_mpl.data(), G, g_prior,
		                    index_row.data(), index_col.data(), &sub_qp, size_node.data(), data, freq_data,
		                    &length_freq_data, alpha_ijl, &alpha_jl, &log_alpha_ijl, &log_alpha_jl,
		                    &copy_n, &dim, changed_nodes.data());

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
	*counter_all_g = count_all_g;
}

void dgm_bdmcmc_mpl_binary_map_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
            int data[], int freq_data[], int *length_f_data, double *alpha_ijl, int *n, int *p, 
            int all_graphs[], double all_weights[], 
            char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
            int *multi_update , int *print)
{
	double scale;
	dgm_bdmcmc_mpl_binary_map_multi_update_scaled(iter, burnin, G, g_prior, data, freq_data,
	                                              length_f_data, alpha_ijl, n, p, all_graphs,
	                                              all_weights, sample_graphs, graph_weights,
	                                              size_sample_g, counter_all_g, multi_update, print,
	                                              &scale, nullptr);
}
               
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing the Marginal pseudo-likelihood for discrete data
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_mpl_dis(int *node, int mb_node[], int *size_node, double *log_mpl_node,
                  int data[], int freq_data[], int *length_freq_data,
                  int max_range_nodes[], double *alpha_ijl, int *)
{
	const int rows = *length_freq_data;
	const int categories = max_range_nodes[*node];
	const double alpha = *alpha_ijl;
	const double total_alpha = categories * alpha;
	const double log_alpha = lgammafn(alpha);
	const double log_total_alpha = lgammafn(total_alpha);
	const int *response = data + *node * rows;

	// Group by the observed blanket values directly. Mixed-radix integer keys
	// can collide or overflow for large blankets.
	std::map<vector<int>, std::map<int, int>> groups;
	vector<int> blanket_values(*size_node);
	for (int row = 0; row < rows; ++row)
	{
		if (freq_data[row] == 0)
			continue;
		for (int neighbor = 0; neighbor < *size_node; ++neighbor)
			blanket_values[neighbor] = data[mb_node[neighbor] * rows + row];
		groups[blanket_values][response[row]] += freq_data[row];
	}

	*log_mpl_node = 0.0;
	for (const auto &group : groups)
	{
		int group_count = 0;
		double response_score = 0.0;
		for (const auto &outcome : group.second)
		{
			group_count += outcome.second;
			response_score += lgammafn(outcome.second + alpha) - log_alpha;
		}
		*log_mpl_node += response_score - (lgammafn(group_count + total_alpha) - log_total_alpha);
	}
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing birth-death rates for dgm_mpl method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void rates_gm_mpl_dis(double rates[], double log_ratio_g_prior[], double curr_log_mpl[], int G[], double g_prior[],  
            int index_row[], int index_col[], int *sub_qp, int size_node[], int data[], int freq_data[], 
            int *length_freq_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p)
{
	int dim = *p;
	
	#pragma omp parallel
	{
		int i, j, ij, t, nodexdim, count_mb, size_node_i_new, size_node_j_new;
		double log_mpl_i_new, log_mpl_j_new, log_rate;
		
		int *mb_node_i_new = new int[ dim ];          // For dynamic memory used
		int *mb_node_j_new = new int[ dim ];          // For dynamic memory used

		#pragma omp for
		for(int counter = 0; counter < *sub_qp; counter++)
		{
			i  = index_row[ counter ];
			j  = index_col[ counter ];
			ij = j * dim + i;

			if(g_prior[ij] != 0.0 && g_prior[ij] != 1.0)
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
    			
    			log_mpl_dis(&i, mb_node_i_new, &size_node_i_new, &log_mpl_i_new, data, freq_data, length_freq_data, max_range_nodes, alpha_ijl, n);		
    			log_mpl_dis(&j, mb_node_j_new, &size_node_j_new, &log_mpl_j_new, data, freq_data, length_freq_data, max_range_nodes, alpha_ijl, n);		
    																		
    			log_rate = log_mpl_i_new + log_mpl_j_new - curr_log_mpl[ i ] - curr_log_mpl[ j ];
    			log_rate = (G[ ij ]) ? log_rate - log_ratio_g_prior[ ij ] : log_rate + log_ratio_g_prior[ ij ];
    			
    			rates[ counter ] = std::min(log_rate, 0.0);
			}
		}
		
		delete[] mb_node_i_new;
		delete[] mb_node_j_new;
	}	
}			
   
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_ma(int *iter, int *burnin, int G[], double g_prior[], int data[], int freq_data[], int *length_f_data, 
               int max_range_nodes[], double *alpha_ijl, int *n, int *p, double p_links[], int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print, iteration = *iter, burn_in = *burnin, copy_n = *n;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;
	
	vector<double> p_links_Cpp(pxp, 0.0); 
	
	// Counting size of notes
	vector<int>size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}

	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |
				
		rates_gm_mpl_dis(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
		// Selecting an edge based on birth and death rates
		const int selected_count = select_mpl_edges(rates, 1, &index_selected_edge, log_weight);

// - - - Saving result- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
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
		log_mpl_dis(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_dis(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < pxp; i++)
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
}
       
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_map_scaled(int *iter, int *burnin, int G[], double g_prior[], int data[], 
                int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
                int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *print,
                double *log_weight_scale, double log_all_weights[])
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = 0;
	int index_selected_edge, selected_edge_i, selected_edge_j, selected_edge_ij, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	int qp = dim * (dim - 1) / 2;
	
	double log_weight;
	bool this_one;

	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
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
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc++)
	{
		report_mcmc_progress(i_mcmc + 1, iteration, progress_interval);
	  				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |
				
		rates_gm_mpl_dis(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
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
		log_mpl_dis(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_dis(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
}

void dgm_bdmcmc_mpl_map(int *iter, int *burnin, int G[], double g_prior[], int data[], 
                int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
                int all_graphs[], double all_weights[], 
                char *sample_graphs[], double graph_weights[], int *size_sample_g, int *print)
{
	double scale;
	dgm_bdmcmc_mpl_map_scaled(iter, burnin, G, g_prior, data, freq_data, length_f_data, max_range_nodes,
	                          alpha_ijl, n, p, all_graphs, all_weights, sample_graphs, graph_weights,
	                          size_sample_g, print, &scale, nullptr);
}
        
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_ma_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
            int data[], int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
            double p_links[], int *multi_update, int *print)
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, multi_update_C = *multi_update;
	int selected_edge_i, selected_edge_j, selected_edge_ij;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	
	double sum_weights = 0.0, log_scale = R_NegInf, log_weight;

	vector<double> p_links_Cpp(pxp, 0.0); 

	// Count size of notes
	vector<int> size_node(dim, 0);
	for(i = 0; i < dim; i++)
	{
		nodexdim = i * dim;
		for(j = 0; j < dim; j++) size_node[ i ] += G[ nodexdim + j ];
	}

	// Caclulating the log_likelihood for the current graph G
	vector<int>mb_node(dim);     
	vector<double>curr_log_mpl(dim);

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |
				
		rates_gm_mpl_dis(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
		// Selecting multiple edges based on birth and death rates
		const int target = mpl_batch_target(i_mcmc, iteration, burn_in, std::min(multi_update_C, sub_qp));
		const int selected_count = select_mpl_edges(rates, target, index_selected_edges.data(), log_weight);
		size_index = std::max(1, selected_count);

// - - - Saving result- - - - - - - - - - - - - -  - - - - - - - - - - - - - - - - - - - - - - - - |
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

		// Updating graph based on selected edges
		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		for (i = 0; i < selected_count; i++)
		{
			selected_edge_i = index_row[ index_selected_edges[ i ] ];
			selected_edge_j = index_col[ index_selected_edges[ i ] ];
			changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
			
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
		}

		for (int node = 0; node < dim; ++node)
		{
			if (!changed_nodes[node])
				continue;
			count_mb = 0;
			for (int neighbor = 0; neighbor < dim; ++neighbor)
				if (G[node * dim + neighbor])
					mb_node[count_mb++] = neighbor;
			log_mpl_dis(&node, mb_node.data(), &size_node[node], &curr_log_mpl[node], data, freq_data,
			            &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		}

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < pxp; i++) 
		p_links[ i ] = p_links_Cpp[ i ] / sum_weights;
}
    
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// birth-death MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_bdmcmc_mpl_map_multi_update_scaled(int *iter, int *burnin, int G[], double g_prior[], 
            int data[], int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
            int all_graphs[], double all_weights[], 
            char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
            int *multi_update , int *print,
            double *log_weight_scale, double log_all_weights[])
{
	validate_mpl_iterations(*iter, *burnin, *multi_update);
	int length_freq_data = *length_f_data, print_c = *print, multi_update_C = *multi_update;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = *counter_all_g;
	int selected_edge_i, selected_edge_j, selected_edge_ij, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	
	double log_weight;
	bool this_one;

	int qp = dim * (dim - 1) / 2;
	vector<char> char_g(qp);              // char string_g[pp];
	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);
	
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

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

// - - - main loop for birth-death MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - |
	const int progress_interval = mcmc_progress_interval(iteration, print_c);
	GetRNGstate();
	for(int i_mcmc = 0; i_mcmc < iteration; i_mcmc += size_index)
	{

	 				
// - - - STEP 1: calculating birth and death rates - - - - - - - - - - - - - - - - - - - - - - - - |
				
		rates_gm_mpl_dis(rates.data(), &log_ratio_g_prior[0], &curr_log_mpl[0], G, g_prior, &index_row[0], &index_col[0], &sub_qp, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
		// Selecting multiple edges based on birth and death rates
		const int target = mpl_batch_target(i_mcmc, iteration, burn_in, std::min(multi_update_C, sub_qp));
		const int selected_count = select_mpl_edges(rates, target, index_selected_edges.data(), log_weight);
		size_index = std::max(1, selected_count);

// - - - Saving result - - - - - - - - - - - -  - - - - - - - - - - - - - - - - - - - - - - - - - -|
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
			
		// Updating graph based on selected edges
		std::fill(changed_nodes.begin(), changed_nodes.end(), 0);
		for (i = 0; i < selected_count; i++)
		{
			selected_edge_i = index_row[ index_selected_edges[ i ] ];
			selected_edge_j = index_col[ index_selected_edges[ i ] ];
			changed_nodes[selected_edge_i] = changed_nodes[selected_edge_j] = 1;
			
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
		}

		for (int node = 0; node < dim; ++node)
		{
			if (!changed_nodes[node])
				continue;
			count_mb = 0;
			for (int neighbor = 0; neighbor < dim; ++neighbor)
				if (G[node * dim + neighbor])
					mb_node[count_mb++] = neighbor;
			log_mpl_dis(&node, mb_node.data(), &size_node[node], &curr_log_mpl[node], data, freq_data,
			            &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		}

		report_mcmc_progress(i_mcmc + size_index, iteration, progress_interval, size_index);
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	#pragma omp parallel for
	for(int i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*log_weight_scale = finalize_mpl_weights(count_all_g, all_graphs, all_weights,
	                                         size_sample_graph, graph_weights, log_all_weights);
	*size_sample_g = size_sample_graph;
	*counter_all_g = count_all_g;
}

void dgm_bdmcmc_mpl_map_multi_update(int *iter, int *burnin, int G[], double g_prior[], 
            int data[], int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
            int all_graphs[], double all_weights[], 
            char *sample_graphs[], double graph_weights[], int *size_sample_g, int *counter_all_g,
            int *multi_update , int *print)
{
	double scale;
	dgm_bdmcmc_mpl_map_multi_update_scaled(iter, burnin, G, g_prior, data, freq_data, length_f_data,
	                                       max_range_nodes, alpha_ijl, n, p, all_graphs, all_weights,
	                                       sample_graphs, graph_weights, size_sample_g, counter_all_g,
	                                       multi_update, print, &scale, nullptr);
}
               
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Computing alpha (probability of acceptness) in RJ-MCMC algorithm for dgm_mpl method
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void log_alpha_rjmcmc_gm_mpl_dis(double *log_alpha_ij, double log_ratio_g_prior[], int *i, int *j, 
            double curr_log_mpl[], int G[], int size_node[], int data[], int freq_data[], 
            int *length_freq_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p)
{
	int t, nodexdim, count_mb, dim = *p, size_node_i_new, size_node_j_new;
	double log_mpl_i_new, log_mpl_j_new;

	vector<int>mb_node_i_new(dim);     
	vector<int>mb_node_j_new(dim);     
	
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
	
	log_mpl_dis(i, &mb_node_i_new[0], &size_node_i_new, &log_mpl_i_new, data, freq_data, length_freq_data, max_range_nodes, alpha_ijl, n);		
	log_mpl_dis(j, &mb_node_j_new[0], &size_node_j_new, &log_mpl_j_new, data, freq_data, length_freq_data, max_range_nodes, alpha_ijl, n);		
																
	*log_alpha_ij = log_mpl_i_new + log_mpl_j_new - curr_log_mpl[ *i ] - curr_log_mpl[ *j ];
	*log_alpha_ij = (G[ ij ]) ? *log_alpha_ij - log_ratio_g_prior[ ij ] : *log_alpha_ij + log_ratio_g_prior[ ij ];
	
}			
   
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Reversible Jump MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for Bayesian model averaging (MA)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_rjmcmc_mpl_ma(int *iter, int *burnin, int G[], double g_prior[], 
                int data[], int freq_data[], int *length_f_data, 
                int max_range_nodes[], double *alpha_ijl, int *n, int *p, double p_links[], int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n;
	int selected_edge, selected_edge_i, selected_edge_j;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	int qp = dim * (dim - 1) / 2;
	
	double log_alpha_ij;
	
	vector<double>p_links_Cpp(pxp, 0.0); 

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
	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
	}

	vector<double> log_ratio_g_prior(pxp);	
	for(j = 1; j < dim; j++)
	    for(i = 0; i < j; i++)
	    {
	        ij = j * dim + i;
	        log_ratio_g_prior[ ij ] = log(static_cast<double>(g_prior[ ij ] / (1 - g_prior[ ij ])));
	    }
	    
	// For finding the index of selected edge 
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
				
		log_alpha_rjmcmc_gm_mpl_dis(&log_alpha_ij, &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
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
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		log_mpl_dis(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_dis(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);

// - - - Saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
		if(i_mcmc >= burn_in)
			for(i = 0; i < pxp ; i++)
				p_links_Cpp[ i ] += G[ i ];
// - - - End of saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|				
	} 
	PutRNGstate();
// - - - End of MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|

	memcpy(&p_links[0], &p_links_Cpp[0], sizeof(double) * pxp);    
}
     
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Reversible Jump MCMC for Graphical models for discrete data with marginal pseudo-likelihood  
// it is for maximum a posterior probability estimation (MAP)
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
void dgm_rjmcmc_mpl_map(int *iter, int *burnin, int G[], double g_prior[], int data[], 
            int freq_data[], int *length_f_data, int max_range_nodes[], double *alpha_ijl, int *n, int *p, 
            int all_graphs[], double all_weights[], 
            char *sample_graphs[], double graph_weights[], int *size_sample_g, int *print)
{
	validate_mpl_iterations(*iter, *burnin);
	int length_freq_data = *length_f_data, print_c = *print;
	int iteration = *iter, burn_in = *burnin, copy_n = *n, count_all_g = 0;
	int selected_edge, selected_edge_i, selected_edge_j, size_sample_graph = *size_sample_g;
	int nodexdim, count_mb, t, i, j, ij, counter, dim = *p, pxp = dim * dim;
	int qp = dim * (dim - 1) / 2;
	
	double log_alpha_ij;
	bool this_one;
	
	vector<char> char_g(qp);              // char string_g[pp];
	string string_g;
	vector<string> sample_graphs_C(iteration - burn_in);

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

	for(i = 0; i < dim; i++) 
	{ 
		if(size_node[ i ] > 0)
		{	
			nodexdim = i * dim;
			count_mb = 0;   
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}
				
		log_mpl_dis(&i, &mb_node[0], &size_node[i], &curr_log_mpl[i], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		if (!std::isfinite(curr_log_mpl[i]))
			Rf_error("Could not compute the starting discrete marginal pseudo-likelihood");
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

// - - main loop for Reversible Jump MCMC sampling algorithm - - - - - - - - - - - - - - - - - - - |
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
				
		log_alpha_rjmcmc_gm_mpl_dis(&log_alpha_ij, &log_ratio_g_prior[0], &selected_edge_i, &selected_edge_j, &curr_log_mpl[0], G, &size_node[0], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n, &dim);
		
// - - - End of calculating log_alpha_ij - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |		
		  		
		// Selecting an edge and updating G (graph)
		if(log(static_cast<double>(unif_rand())) < log_alpha_ij)
		{
			ij      = selected_edge_j * dim + selected_edge_i;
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
		if(size_node[ selected_edge_i ] > 0)
		{	
			nodexdim = selected_edge_i * dim;
			count_mb = 0;  
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}				
		log_mpl_dis(&selected_edge_i, &mb_node[0], &size_node[ selected_edge_i ], &curr_log_mpl[ selected_edge_i ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);
		
		if(size_node[ selected_edge_j ] > 0)
		{	
			nodexdim = selected_edge_j * dim;
			count_mb = 0;    
			for(t = 0; t < dim; t++) 
				if(G[ nodexdim + t ]) mb_node[ count_mb++ ] = t;
		}	
		log_mpl_dis(&selected_edge_j, &mb_node[0], &size_node[ selected_edge_j ], &curr_log_mpl[ selected_edge_j ], data, freq_data, &length_freq_data, max_range_nodes, alpha_ijl, &copy_n);

// - - - Saving result - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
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
	for(int i = 0; i < size_sample_graph; i++) 
	{
		sample_graphs_C[ i ].copy(sample_graphs[ i ], qp, 0);
		sample_graphs[ i ][ qp ] = '\0';
	}
	
	*size_sample_g = size_sample_graph;
}
        
} // End of exturn "C"
