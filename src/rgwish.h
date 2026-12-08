// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
//     Copyright (C) 2012 - 2020  Reza Mohammadi                                                   |
//                                                                                                 |
//     This file is part of BDgraph package.                                                       |
//                                                                                                 |
//     BDgraph is free software: you can redistribute it and/or modify it under                    |
//     the terms of the GNU General Public License as published by the Free                        |
//     Software Foundation; see <https://cran.r-project.org/web/licenses/GPL-3>.                   |
//                                                                                                 |
//     Maintainer: Reza Mohammadi <a.mohammadi@uva.nl>                                             |
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
  
#ifndef rgwish_H
#define rgwish_H

#include "matrix.h"

// Toggle edge (i, j) for i < j, conditional on the shared precision entries.
// The caller holds R's RNG state and provides dim * dim scratch entries in copyK.
void update_gwish_edge(int G[], int size_node[], double K[], double sigma[],
                       const double Ds[], double copyK[], int i, int j,
                       double b_star, int dim);

// Compute a symmetric covariance from a positive-definite precision matrix.
bool invert_gwish_precision(const double K[], double sigma[], int dim);

// Run a column-wise G-Wishart Gibbs sweep. The caller holds R's RNG state.
void refresh_gwish_precision(const int G[], double K[], double sigma[],
                              const double Ds[], double b_star, int dim);

// Run the projection draw with caller-owned scratch storage and R RNG state.
void rgwish_sigma_real(const int G[], const int size_node[], double Ts[], double K[], double sigma[],
                       double b_star, int dim, double threshold, double sigma_start[], double inv_C[],
                       double beta_star[], double sigma_i[], vector<double> &sigma_start_N_i,
                       vector<double> &sigma_N_i, vector<int> &N_i);

extern "C" {
	void rwish_c(double Ts[], double K[], int *b, int *p);
	void rwish_c_real(double Ts[], double K[], double *b, int *p);

    void rgwish_c(int G[], double Ts[], double K[], int *b, int *p, double *threshold);
    void rgwish_c_real(int G[], double Ts[], double K[], double *b, int *p, double *threshold);

	void rgwish_sigma(int G[], int size_node[], double Ts[], double K[], double sigma[], int *b_star, 
					int *p, double *threshold,
					double sigma_start[], double inv_C[], double beta_star[], double sigma_i[], 
					vector<double> &sigma_start_N_i, vector<double> &sigma_N_i, vector<int> &N_i);

	void log_exp_mc(int G[], int nu[], int *b, double H[], int *check_H, int *mc, int *p, double f_T[]);
	void log_exp_mc_real(int G[], int nu[], double *b, double H[], int *check_H, int *mc, int *p, double f_T[]);
}

#endif
