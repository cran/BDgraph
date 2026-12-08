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
  
#include "rgwish.h"
#include <cmath>
#include <Rinternals.h>

static void check_wishart_parameters(double b, int dim)
{
	if (dim < 1 || dim > INT_MAX / dim)
		Rf_error("Invalid matrix dimension for a Wishart draw");
	if (!(b > 0.0) || !std::isfinite(b))
		Rf_error("The Wishart shape must be positive and finite");
}

static void draw_bartlett_factor(double factor[], double b, int dim)
{
	std::fill_n(factor, dim * dim, 0.0);
	for (int j = 0; j < dim; ++j)
		factor[j * dim + j] = std::sqrt(Rf_rgamma(0.5 * (b + (dim - j - 1)), 2.0));
	for (int j = 1; j < dim; ++j)
		for (int i = 0; i < j; ++i)
			factor[j * dim + i] = norm_rand();
}

static bool scale_bartlett_factor(double factor[], double Ts[], int dim)
{
	char right = 'R', upper = 'U', no_transpose = 'N', nonunit = 'N';
	double one = 1.0;
	F77_NAME(dtrmm)(&right, &upper, &no_transpose, &nonunit, &dim, &dim,
	                &one, Ts, &dim, factor, &dim FCONE FCONE FCONE FCONE);
	for (int j = 0; j < dim; ++j)
		if (!(factor[j * dim + j] > 0.0))
			return false;
	return std::all_of(factor, factor + dim * dim, [](double entry) {
		return std::isfinite(entry);
	});
}

extern "C" void rwish_c_real(double Ts[], double K[], double *b, int *p)
{
	int dim = *p;
	check_wishart_parameters(*b, dim);
	double *factor = reinterpret_cast<double *>(R_alloc(dim * dim, sizeof(double)));
	GetRNGstate();
	draw_bartlett_factor(factor, *b, dim);
	PutRNGstate();
	if (!scale_bartlett_factor(factor, Ts, dim))
		Rf_error("Could not form a finite Wishart factor");

	char transpose = 'T', no_transpose = 'N';
	double one = 1.0, zero = 0.0;
	F77_NAME(dgemm)(&transpose, &no_transpose, &dim, &dim, &dim, &one,
	                factor, &dim, factor, &dim, &zero, K, &dim FCONE FCONE);
	if (!std::all_of(K, K + dim * dim, [](double entry) { return std::isfinite(entry); }))
		Rf_error("The Wishart draw is outside the representable numerical range");
	for (int j = 0; j < dim; ++j)
		if (!(K[j * dim + j] > 0.0))
			Rf_error("The Wishart draw has a nonpositive diagonal");
}

void rwish_c(double Ts[], double K[], int *b, int *p)
{
	double shape = *b;
	rwish_c_real(Ts, K, &shape, p);
}

static void check_projection_interrupt(bool caller_holds_rng)
{
	if (!caller_holds_rng)
	{
		R_CheckUserInterrupt();
		return;
	}
	R_UnwindProtect(
		[](void *) -> SEXP { R_CheckUserInterrupt(); return R_NilValue; },
		nullptr,
		[](void *, Rboolean jumping) { if (jumping) PutRNGstate(); },
		nullptr, nullptr);
}

static const char *draw_projected_wishart(const int G[], const int size_node[],
                                          double Ts[], double K[], double sigma[],
                                          double b, int dim, double threshold,
                                          double reference[], double scratch[],
                                          double coefficients[], double updated_column[],
                                          double neighbor_rhs[], double neighbor_covariance[],
                                          int neighbors[], bool caller_holds_rng)
{
	if (!(b > 0.0) || !std::isfinite(b))
		return "The Wishart shape must be positive and finite";
	if (!(threshold > 0.0) || !std::isfinite(threshold))
		return "The G-Wishart projection threshold must be positive and finite";

	const int matrix_size = dim * dim;
	char left = 'L', upper = 'U', no_transpose = 'N', transpose = 'T', nonunit = 'N';
	double one = 1.0, zero = 0.0;
	int one_rhs = 1;
	if (!caller_holds_rng)
		GetRNGstate();
	draw_bartlett_factor(reference, b, dim);
	if (!caller_holds_rng)
		PutRNGstate();
	if (!scale_bartlett_factor(reference, Ts, dim))
		return "Could not form a finite G-Wishart factor";

	// Obtain the initial covariance from the inverse of the triangular factor.
	std::fill_n(scratch, matrix_size, 0.0);
	for (int j = 0; j < dim; ++j)
		scratch[j * dim + j] = 1.0;
	F77_NAME(dtrsm)(&left, &upper, &no_transpose, &nonunit, &dim, &dim,
	                &one, reference, &dim, scratch, &dim FCONE FCONE FCONE FCONE);
	F77_NAME(dgemm)(&no_transpose, &transpose, &dim, &dim, &dim, &one,
	                scratch, &dim, scratch, &dim, &zero, reference, &dim FCONE FCONE);

	// The same projection on the standardized covariance is invariant to scale.
	double *deviations = scratch;
	for (int j = 0; j < dim; ++j)
	{
		const double diagonal = reference[j * dim + j];
		if (!(diagonal > 0.0) || !std::isfinite(diagonal))
			return "Could not form a finite positive G-Wishart covariance";
		deviations[j] = std::sqrt(diagonal);
	}
	for (int j = 0; j < dim; ++j)
	{
		for (int i = 0; i < j; ++i)
		{
			const double correlation = reference[j * dim + i] / deviations[i] / deviations[j];
			if (!std::isfinite(correlation))
				return "Could not standardize the G-Wishart covariance";
			reference[j * dim + i] = reference[i * dim + j] = correlation;
		}
		reference[j * dim + j] = 1.0;
	}
	std::copy_n(reference, matrix_size, sigma);

	constexpr int max_sweeps = 5000;
	const double roundoff = 64.0 * dim * std::numeric_limits<double>::epsilon();
	const double step_tolerance = std::max(threshold, roundoff);
	// Even a loose stopping tolerance should return a graph-constrained precision.
	const double graph_tolerance = std::max(roundoff, std::min(threshold, 1e-8));
	bool converged = false;
	for (int sweep = 0; sweep < max_sweeps; ++sweep)
	{
		if (sweep % 32 == 0 && (sweep > 0 || !caller_holds_rng))
			check_projection_interrupt(caller_holds_rng);

		double max_change = 0.0;
		for (int j = 0; j < dim; ++j)
		{
			const int offset = j * dim;
			int degree = 0;
			if (!size_node || size_node[j] > 0)
				for (int k = 0; k < dim; ++k)
					if (k != j && G[offset + k])
					{
						neighbors[degree] = k;
						neighbor_rhs[degree++] = reference[offset + k];
					}

			std::fill_n(updated_column, dim, 0.0);
			if (degree > 0)
			{
				sub_matrix_upper(sigma, neighbor_covariance, neighbors, &degree, &dim);
				int info;
				F77_NAME(dposv)(&upper, &degree, &one_rhs, neighbor_covariance, &degree,
				                neighbor_rhs, &degree, &info FCONE);
				if (info != 0)
					return "Could not solve a G-Wishart projection system";
				std::fill_n(coefficients, dim, 0.0);
				for (int k = 0; k < degree; ++k)
					coefficients[neighbors[k]] = neighbor_rhs[k];
				F77_NAME(dsymv)(&upper, &dim, &one, sigma, &dim, coefficients, &one_rhs,
				                &zero, updated_column, &one_rhs FCONE);
			}
			for (int k = 0; k < dim; ++k)
				if (k != j)
				{
					const double updated = updated_column[k];
					if (!std::isfinite(updated))
						return "The G-Wishart projection produced a nonfinite covariance";
					max_change = std::max(max_change, std::abs(updated - sigma[offset + k]));
					sigma[offset + k] = sigma[k * dim + j] = updated;
				}
		}
		if (max_change > step_tolerance)
			continue;
		if (!invert_gwish_precision(sigma, K, dim))
			return "Could not invert the projected G-Wishart covariance";

		for (int j = 0; j < dim; ++j)
			updated_column[j] = std::sqrt(K[j * dim + j]);
		double graph_residual = 0.0;
		for (int j = 1; j < dim; ++j)
			for (int i = 0; i < j; ++i)
				if (!G[j * dim + i])
					graph_residual = std::max(graph_residual,
						std::abs(K[j * dim + i]) / updated_column[i] / updated_column[j]);

		if (graph_residual <= graph_tolerance)
		{
			converged = true;
			break;
		}
		if (max_change == 0.0)
			break;
	}
	if (!converged)
		return "The G-Wishart projection did not converge to a graph-constrained precision";

	for (int j = 0; j < dim; ++j)
		for (int i = 0; i <= j; ++i)
		{
			const double scale = deviations[i] * deviations[j];
			const double covariance = sigma[j * dim + i] * scale;
			const double precision = K[j * dim + i] / scale;
			if (!std::isfinite(covariance) || !std::isfinite(precision) ||
			    (i == j && (!(covariance > 0.0) || !(precision > 0.0))))
				return "The G-Wishart draw is outside the representable numerical range";
			sigma[j * dim + i] = sigma[i * dim + j] = covariance;
			K[j * dim + i] = K[i * dim + j] = precision;
		}
	std::copy_n(K, matrix_size, scratch);
	int info;
	F77_NAME(dpotrf)(&upper, &dim, scratch, &dim, &info FCONE);
	return info == 0 ? nullptr : "The projected G-Wishart precision is not positive definite";
}

extern "C" void rgwish_c_real(int G[], double Ts[], double K[], double *b, int *p,
                             double *threshold)
{
	const int dim = *p;
	check_wishart_parameters(*b, dim);
	const int matrix_size = dim * dim;
	double *sigma = reinterpret_cast<double *>(R_alloc(matrix_size, sizeof(double)));
	double *reference = reinterpret_cast<double *>(R_alloc(matrix_size, sizeof(double)));
	double *scratch = reinterpret_cast<double *>(R_alloc(matrix_size, sizeof(double)));
	double *coefficients = reinterpret_cast<double *>(R_alloc(dim, sizeof(double)));
	double *updated_column = reinterpret_cast<double *>(R_alloc(dim, sizeof(double)));
	double *neighbor_rhs = reinterpret_cast<double *>(R_alloc(dim, sizeof(double)));
	double *neighbor_covariance = reinterpret_cast<double *>(R_alloc(matrix_size, sizeof(double)));
	int *neighbors = reinterpret_cast<int *>(R_alloc(dim, sizeof(int)));
	const char *projection_error = draw_projected_wishart(G, nullptr, Ts, K, sigma, *b, dim, *threshold,
	                                                     reference, scratch, coefficients, updated_column,
	                                                     neighbor_rhs, neighbor_covariance, neighbors, false);
	if (projection_error)
		Rf_error("%s", projection_error);
}

void rgwish_c(int G[], double Ts[], double K[], int *b, int *p, double *threshold)
{
	double shape = *b;
	rgwish_c_real(G, Ts, K, &shape, p, threshold);
}

// The MCMC caller supplies scratch storage and owns R's RNG state.
void rgwish_sigma_real(const int G[], const int size_node[], double Ts[], double K[], double sigma[],
                       double b_star, int dim, double threshold, double sigma_start[], double inv_C[],
                       double beta_star[], double sigma_i[], vector<double> &sigma_start_N_i,
                       vector<double> &sigma_N_i, vector<int> &N_i)
{
	const char *projection_error = draw_projected_wishart(G, size_node, Ts, K, sigma, b_star, dim, threshold,
	                                                     sigma_start, inv_C, beta_star, sigma_i,
	                                                     sigma_start_N_i.data(), sigma_N_i.data(), N_i.data(), true);
	if (projection_error)
	{
		PutRNGstate();
		Rf_error("%s", projection_error);
	}
}

void rgwish_sigma(int G[], int size_node[], double Ts[], double K[], double sigma[],
                  int *b_star, int *p, double *threshold,
                  double sigma_start[], double inv_C[], double beta_star[], double sigma_i[],
                  vector<double> &sigma_start_N_i, vector<double> &sigma_N_i, vector<int> &N_i)
{
	rgwish_sigma_real(G, size_node, Ts, K, sigma, *b_star, *p, *threshold, sigma_start, inv_C,
	                  beta_star, sigma_i, sigma_start_N_i, sigma_N_i, N_i);
}

void update_gwish_edge(int G[], int size_node[], double K[], double sigma[],
                       const double Ds[], double copyK[], int i, int j,
                       double b_star, int dim)
{
	const int ij = j * dim + i;
	const int jj = j * dim + j;
	const double Dsjj = Ds[jj];
	const bool birth = G[ij] == 0;
	int minor_dim = dim - 1, one = 1, info;
	char upper = 'U', transpose = 'T', nonunit = 'N';

	vector<int> retained(minor_dim);
	for (int k = 0; k < minor_dim; ++k)
		retained[k] = k < j ? k : k + 1;
	sub_matrix_upper(K, copyK, retained.data(), &minor_dim, &dim);
	F77_NAME(dpotrf)(&upper, &minor_dim, copyK, &minor_dim, &info FCONE);
	if (info != 0)
		Rf_error("Could not factor the precision submatrix for a G-Wishart edge update");

	// If K[-j,-j] = U' U, transform column j with U^{-T}.
	vector<double> column(minor_dim);
	sub_row_mins(K, column.data(), &j, &dim);
	column[i] = 0.0;  // i < j, so omitting j leaves the edge at index i.
	F77_NAME(dtrsv)(&upper, &transpose, &nonunit, &minor_dim, copyK, &minor_dim,
	                column.data(), &one FCONE FCONE FCONE);

	double edge = 0.0;
	if (birth)
	{
		vector<double> direction(minor_dim, 0.0);
		direction[i] = 1.0;
		F77_NAME(dtrsv)(&upper, &transpose, &nonunit, &minor_dim, copyK, &minor_dim,
		                direction.data(), &one FCONE FCONE FCONE);
		const double qii = F77_NAME(ddot)(&minor_dim, direction.data(), &one, direction.data(), &one);
		const double qiz = F77_NAME(ddot)(&minor_dim, direction.data(), &one, column.data(), &one);
		edge = -(qiz + Ds[ij] / Dsjj) / qii + (norm_rand() / sqrt(Dsjj)) / sqrt(qii);
		F77_NAME(daxpy)(&minor_dim, &edge, direction.data(), &one, column.data(), &one);
	}

	const double schur = Rf_rgamma(0.5 * b_star, 2.0 / Dsjj);
	const double quadratic = F77_NAME(ddot)(&minor_dim, column.data(), &one, column.data(), &one);
	const double diagonal = schur + quadratic;
	if (!(diagonal > quadratic) || !std::isfinite(diagonal))
		Rf_error("Invalid Schur complement in G-Wishart edge update");
	K[ij] = K[i * dim + j] = edge;
	K[jj] = diagonal;
	if (!invert_gwish_precision(K, sigma, dim))
		Rf_error("Could not invert the precision matrix after a G-Wishart edge update");

	G[ij] = G[i * dim + j] = birth;
	const int degree_change = birth ? 1 : -1;
	size_node[i] += degree_change;
	size_node[j] += degree_change;
}

static bool invert_spd_upper(double matrix[], int dim)
{
	char upper = 'U';
	int info;
	F77_NAME(dpotrf)(&upper, &dim, matrix, &dim, &info FCONE);
	if (info != 0)
		return false;
	F77_NAME(dpotri)(&upper, &dim, matrix, &dim, &info FCONE);
	if (info != 0)
		return false;

	for (int j = 0; j < dim; ++j)
	{
		if (!(matrix[j * dim + j] > 0.0))
			return false;
		for (int i = 0; i <= j; ++i)
		{
			if (!std::isfinite(matrix[j * dim + i]))
				return false;
			matrix[i * dim + j] = matrix[j * dim + i];
		}
	}
	return true;
}

bool invert_gwish_precision(const double K[], double sigma[], int dim)
{
	memcpy(sigma, K, sizeof(double) * dim * dim);
	return invert_spd_upper(sigma, dim);
}

void refresh_gwish_precision(const int G[], double K[], double sigma[],
                              const double Ds[], double b_star, int dim)
{
	int minor_dim = dim - 1, one = 1;
	char upper = 'U', transpose = 'T', no_transpose = 'N', nonunit = 'N';
	const double cancellation_limit = sqrt(std::numeric_limits<double>::epsilon());
	vector<int> retained(minor_dim), neighbors;
	neighbors.reserve(minor_dim);
	vector<double> minor_inverse, active_factor, scaled_column(minor_dim);
	vector<double> normal_draw(minor_dim), column(minor_dim), product(minor_dim);
	bool has_edges = false;

	for (int j = 0; j < dim; ++j)
	{
		const int jj = j * dim + j;
		const double Dsjj = Ds[jj];
		neighbors.clear();
		for (int i = 0; i < minor_dim; ++i)
		{
			retained[i] = i < j ? i : i + 1;
			if (G[j * dim + retained[i]])
				neighbors.push_back(i);
		}

		int degree = static_cast<int>(neighbors.size());
		if (degree == 0)
		{
			// An isolated node has an independent Gamma precision diagonal.
			const double draw = Rf_rgamma(0.5 * b_star, 2.0 / Dsjj);
			if (!(draw > 0.0) || !std::isfinite(draw) || !std::isfinite(1.0 / draw))
				Rf_error("Invalid diagonal in G-Wishart Gibbs update");
			K[jj] = draw;
			sigma[jj] = 1.0 / draw;
			continue;
		}
		has_edges = true;

		// Recover K[-j,-j]^{-1} by removing column j from the covariance.
		minor_inverse.resize(minor_dim * minor_dim);
		active_factor.resize(degree * degree);
		const double scale = sqrt(sigma[jj]);
		for (int i = 0; i < minor_dim; ++i)
			scaled_column[i] = sigma[j * dim + retained[i]] / scale;
		bool cached_inverse_ok = true;
		for (int col = 0; col < minor_dim; ++col)
		{
			const int offset = retained[col] * dim;
			for (int row = 0; row <= col; ++row)
				minor_inverse[col * minor_dim + row] =
					std::fma(-scaled_column[col], scaled_column[row], sigma[offset + retained[row]]);
			cached_inverse_ok = cached_inverse_ok &&
				minor_inverse[col * minor_dim + col] > cancellation_limit * sigma[offset + retained[col]];
		}

		const auto factor_active_block = [&]() {
			for (int col = 0; col < degree; ++col)
				for (int row = 0; row <= col; ++row)
					active_factor[col * degree + row] =
						minor_inverse[neighbors[col] * minor_dim + neighbors[row]];
			int info;
			F77_NAME(dpotrf)(&upper, &degree, active_factor.data(), &degree, &info FCONE);
			return info == 0;
		};

		if (!cached_inverse_ok || !factor_active_block())
		{
			sub_matrix_upper(K, minor_inverse.data(), retained.data(), &minor_dim, &dim);
			if (!invert_spd_upper(minor_inverse.data(), minor_dim) || !factor_active_block())
				Rf_error("Could not factor a G-Wishart Gibbs conditional precision");
		}

		// Use the active inverse minor's Cholesky factor and scale by Ds[j,j].
		const double sqrt_Dsjj = sqrt(Dsjj);
		for (int i = 0; i < degree; ++i)
			normal_draw[i] = -Ds[j * dim + retained[neighbors[i]]] / sqrt_Dsjj;
		F77_NAME(dtrsv)(&upper, &transpose, &nonunit, &degree, active_factor.data(), &degree,
		                normal_draw.data(), &one FCONE FCONE FCONE);

		double quadratic = 0.0;
		for (int i = 0; i < degree; ++i)
		{
			normal_draw[i] = (normal_draw[i] + norm_rand()) / sqrt_Dsjj;
			quadratic += normal_draw[i] * normal_draw[i];
		}
		F77_NAME(dtrsv)(&upper, &no_transpose, &nonunit, &degree, active_factor.data(), &degree,
		                normal_draw.data(), &one FCONE FCONE FCONE);

		const double schur = Rf_rgamma(0.5 * b_star, 2.0 / Dsjj);
		const double diagonal = schur + quadratic;
		if (!(diagonal > quadratic) || !std::isfinite(diagonal) || !std::isfinite(1.0 / schur))
			Rf_error("Invalid Schur complement in G-Wishart Gibbs update");
		std::fill(column.begin(), column.end(), 0.0);
		for (int i = 0; i < degree; ++i)
			column[neighbors[i]] = normal_draw[i];
		for (int i = 0; i < minor_dim; ++i)
			K[j * dim + retained[i]] = K[retained[i] * dim + j] = column[i];
		K[jj] = diagonal;

		// Update the covariance for the next column with the block inverse formula.
		double alpha = 1.0, beta = 0.0;
		F77_NAME(dsymv)(&upper, &minor_dim, &alpha, minor_inverse.data(), &minor_dim,
		                column.data(), &one, &beta, product.data(), &one FCONE);
		const double sqrt_schur = sqrt(schur);
		for (int i = 0; i < minor_dim; ++i)
		{
			sigma[j * dim + retained[i]] = sigma[retained[i] * dim + j] = -product[i] / schur;
			product[i] /= sqrt_schur;
		}
		sigma[jj] = 1.0 / schur;
		for (int col = 0; col < minor_dim; ++col)
			for (int row = 0; row <= col; ++row)
				sigma[retained[col] * dim + retained[row]] = sigma[retained[row] * dim + retained[col]] =
					std::fma(product[col], product[row], minor_inverse[col * minor_dim + row]);
	}

	// Recompute the covariance once per sweep to limit accumulated roundoff.
	if (has_edges && !invert_gwish_precision(K, sigma, dim))
		Rf_error("Could not invert the precision matrix after a G-Wishart Gibbs sweep");
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
// Part of function "gnorm"
// which is for calculating Normalizing constant of G-Wishart distribution 
// based on Monto Carlo algorithm
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
extern "C" void log_exp_mc_real(int G[], int nu[], double *b, double H[],
                                int *check_H, int *mc, int *p, double f_T[])
{
	const int dim = *p;
	if (dim < 1 || dim > std::numeric_limits<int>::max() / dim || *mc < 1)
		Rf_error("Invalid dimension or iteration count in G-Wishart Monte Carlo normalization");
	if (!std::isfinite(*b) || *b < 3.0)
		Rf_error("Invalid shape in G-Wishart Monte Carlo normalization");
	for (int i = 0; i < dim; ++i)
		if (nu[i] < 0 || nu[i] >= dim)
			Rf_error("Invalid graph degree in G-Wishart Monte Carlo normalization");

	const bool identity = *check_H == 1;
	double *psi = reinterpret_cast<double *>(R_alloc(static_cast<size_t>(dim) * dim, sizeof(double)));
	// Compute one entry of the product psi * H, using only completed columns.
	const auto transformed_entry = [&](int row, int col, int last_col) {
		double value = 0.0;
		for (int k = row; k <= last_col; ++k)
			value += psi[k * dim + row] * H[col * dim + k];
		return value;
	};

	R_CheckUserInterrupt();
	GetRNGstate();
	for (int iter = 0; iter < *mc; ++iter)
	{
		if (iter > 0 && iter % 64 == 0)
		{
			PutRNGstate();
			R_CheckUserInterrupt();
			GetRNGstate();
		}

		for (int i = 0; i < dim; ++i)
		{
			const double diagonal = sqrt(Rf_rgamma(*b / 2.0 + nu[i] / 2.0, 2.0));
			if (!(diagonal > 0.0) || !std::isfinite(diagonal))
			{
				PutRNGstate();
				Rf_error("Non-finite Cholesky diagonal in G-Wishart Monte Carlo normalization");
			}
			psi[i * dim + i] = diagonal;
		}
		for (int i = 0; i < dim - 1; ++i)
			for (int j = i + 1; j < dim; ++j)
				psi[j * dim + i] = G[j * dim + i] == 1 ? norm_rand() : 0.0;

		double penalty = f_T[iter];
		for (int i = 0; i < dim - 1 && std::isfinite(penalty); ++i)
		{
			const double diagonal = psi[i * dim + i];
			for (int j = i + 1; j < dim && std::isfinite(penalty); ++j)
			{
				const int ij = j * dim + i;
				if (G[ij] != 0)
					continue;

				double completed;
				if (identity)
				{
					double sum = 0.0;
					for (int k = 0; k < i; ++k)
						sum += psi[i * dim + k] * psi[j * dim + k];
					completed = -sum / diagonal;
				}
				else
				{
					completed = -transformed_entry(i, j, j - 1);
					for (int row = 0; row < i; ++row)
						completed -= (transformed_entry(row, i, i) / diagonal) *
						             transformed_entry(row, j, j);
				}

				if (!std::isfinite(completed))
				{
					PutRNGstate();
					Rf_error("Non-finite Cholesky completion in G-Wishart Monte Carlo normalization");
				}
				psi[ij] = completed;
				// If the squared penalty exceeds the numeric range its weight is zero.
				penalty += completed * completed;
			}
		}
		f_T[iter] = penalty;
	}
	PutRNGstate();
}

void log_exp_mc(int G[], int nu[], int *b, double H[], int *check_H, int *mc, int *p, double f_T[])
{
	double real_b = *b;
	log_exp_mc_real(G, nu, &real_b, H, check_H, mc, p, f_T);
}
      
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
     
