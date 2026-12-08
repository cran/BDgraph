// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
//    Copyright (C) 2012 - 2023  Reza Mohammadi                                |
//                                                                             |
//    This file is part of BDgraph package.                                    |
//                                                                             |
//   BDgraph is a free software: you can redistribute it and/or modify it      |
//   under the terms of the GNU General Public License as published by the Free|
//   Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>. |
//                                                                             |
//   Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                           |
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |

#ifndef matrix_H
#define matrix_H

#include "util.h"

vector<double> ggm_birth_normalizer_ratios(int dim, double b);
void ggm_graph_log_ratios(vector<double> &ratios, const vector<double> &normalizer_ratios,
                          const vector<double> &log_prior_odds, const int G[], int dim,
                          const vector<int> &index_row, const vector<int> &index_col);

// Candidate indices and signed log graph ratios are packed in the same order.
void ggm_edge_log_rates(double log_rates[], const double log_graph_ratios[],
                        const int G[], const int size_node[], const int index_row[],
                        const int index_col[], int count, const double Ds[],
                        const double sigma[], const double K[], int dim);

// Keep a batch of edge flips within the current burn-in or retention period.
inline int multi_edge_batch_limit(int jump, int completed, int burn_in, int iteration)
{
    const int boundary = completed < burn_in ? burn_in : iteration;
    return std::min(jump, boundary - completed);
}

extern "C" {
	void sub_matrix(double A[], double sub_A[], int sub[], int *p_sub, int *p);

	void sub_matrix_upper(double A[], double sub_A[], int sub[], int *p_sub, int *p);

	void sub_row_mins(double A[], double sub_A[], int *sub, int *p);

	void sub_rows_mins(double A[], double sub_A[], int *row, int *col, int *p);

	void sub_cols_mins(double A[], double sub_A[], int *row, int *col, int *p);

	void sub_matrices1(double A[], double A12[], double A22[], int *sub, int *p);

	void sub_matrices(double A[], double A11[], double A21[], double A22[], int *row, int *col, int *p);

	void sub_matrices_inv(double A[], double A11_inv[], double A21[], double A22[], int *row, int *col, int *p);
	
	void inverse(double A[], double A_inv[], int *p);

	void inverse_2x2(double B[], double B_inv[]);

	void cholesky(double A[], double U[], int *p);

	void determinant(double A[], double *det_A, int *p);
	
	void select_edge(double rates[], int *index_selected_edge, double *sum_rates, int *qp);

	void select_edge_ts(long double rates[], int *index_selected_edge, long double *sum_rates, int *qp);

	void select_multi_edges(double rates[], int index_selected_edges[], int *size_index, double *sum_rates, int *multi_update, int *qp);

	void rates_bdmcmc_parallel(double rates[], double log_ratio_g_prior[], int G[], int index_row[], int index_col[], int *sub_qp, double Ds[], double Dsijj[],
					            double sigma[], double K[], int *b, int *p);

	void rates_cbdmcmc_parallel(long double rates[], double log_ratio_g_prior[], int G[], int index_row[], int index_col[], int *sub_qp, double r_Ds[], double i_Ds[],
				            double r_sigma[], double i_sigma[], double r_K[], double i_K[], int *b, int *p);

	void log_H_ij(double K[], double sigma[], double *log_Hij, int *selected_edge_i, int *selected_edge_j,
				   double Kj12[], double Kj12xK22_inv[], double K12[], double K12xK22_inv[], double K121[], 
				   double sigmaj12[], double sigmaj22[], double sigma12[], double sigma22[], double sigma11_inv[], double sigma21xsigma11_inv[],
				   int *dim, int *p1, int *p2, int *jj,
				   double *Dsijj, double *Dsij, double *Dsjj);

	void rates_bdmcmc_dmh_parallel(double rates[], double log_ratio_g_prior[], int G[], int index_row[], int index_col[], int *sub_qp, double Ds[], double D[],
								double sigma[], double K[], double sigma_dmh[], 
								double K_dmh[], int *b, int *p);
				            
// - - - - - - - NEW for Lang codes - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -|
	// For Hermitian matrix
	void Hsub_row_mins(double A[], double sub_A[], int *sub, int *p);
		  
	void Hsub_rows_mins(double A[], double sub_A[], int *row, int *col, int *p);

	void Hsub_matrices1(double A[], double A12[], double A22[], int *sub, int *p);

	void Hsub_matrices(double A[], double A11[], double A12[], double A22[], int *row, int *col, int *p);
	
	void cinverse_2x2(double r_B[], double i_B[], double r_B_inv[], double i_B_inv[]);
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
	
	void scale_free(int *G, int *p);
	
	void transfer_data(int r_data[], int data[], int *n, int *p, int *size_unique_data);
}

#endif
