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
#include "rgwish.h"

#include <cmath>
#include <limits>
#include <unordered_map>

template <typename RecordGraph>
static double run_ggm_bdmcmc(int iteration, int burn_in, int G[], const double g_prior[],
                             double K[], int dim, double K_hat[], double b, double b_star,
                             const double Ds[], int print_percent, RecordGraph record_graph)
{
	if (burn_in < 0 || burn_in >= iteration)
		Rf_error("Gaussian single-edge MCMC requires 0 <= burnin < iter");

	constexpr double refresh_rate = 1.0;
	int matrix_size = dim * dim, one = 1;
	vector<double> sigma(matrix_size);
	vector<double> copyK(matrix_size);
	vector<int> size_node(dim, 0);
	vector<int> index_row;
	vector<int> index_col;
	vector<double> log_prior_odds;

	for (int j = 0; j < dim; ++j)
	{
		for (int i = 0; i < j; ++i)
		{
			const int ij = j * dim + i;
			const int ji = i * dim + j;
			const double prior = g_prior[ij];
			if (prior > 0.0 && prior < 1.0)
			{
				index_row.push_back(i);
				index_col.push_back(j);
				log_prior_odds.push_back(std::log(prior) - std::log1p(-prior));
			}
			// Make the starting precision symmetric with exact graph zeros.
			K[ji] = K[ij] = G[ij] ? K[ij] : 0.0;
			size_node[i] += G[ij];
			size_node[j] += G[ij];
		}
	}

	if (!invert_gwish_precision(K, sigma.data(), dim))
	{
		// Removing forbidden edges from a stored precision can make it indefinite.
		std::fill_n(K, matrix_size, 0.0);
		for (int j = 0; j < dim; ++j)
			K[j * dim + j] = b_star / Ds[j * dim + j];
		if (!invert_gwish_precision(K, sigma.data(), dim))
			Rf_error("Could not initialize the Gaussian precision matrix");
	}

	const int edge_count = static_cast<int>(index_row.size());
	vector<double> cumulative_rates(edge_count);
	vector<double> log_graph_ratios(edge_count);
	const auto normalizer_ratios = ggm_birth_normalizer_ratios(dim, b);
	bool graph_changed = edge_count > 0;
	const int progress_interval = mcmc_progress_interval(iteration, print_percent);
	std::fill_n(K_hat, matrix_size, 0.0);
	double sum_weights = 0.0;

	GetRNGstate();
	for (int step = 0; step < iteration; ++step)
	{
		if (step % 1024 == 0)
			R_CheckUserInterrupt();

		if (graph_changed)
		{
			ggm_graph_log_ratios(log_graph_ratios, normalizer_ratios, log_prior_odds, G, dim, index_row, index_col);
			graph_changed = false;
		}
		if (edge_count > 0)
			ggm_edge_log_rates(cumulative_rates.data(), log_graph_ratios.data(), G, size_node.data(),
			                   index_row.data(), index_col.data(), edge_count, Ds, sigma.data(), K, dim);
		double edge_rate = 0.0;
		for (double &log_rate : cumulative_rates)
		{
			if (std::isnan(log_rate))
				Rf_error("Could not compute a Gaussian birth or death rate");
			edge_rate += std::exp(log_rate);
			log_rate = edge_rate;
		}

		const double total_rate = refresh_rate + edge_rate;
		if (step >= burn_in)
		{
			const double weight = 1.0 / total_rate;
			record_graph(step - burn_in, weight);
			F77_NAME(daxpy)(&matrix_size, &weight, K, &one, K_hat, &one);
			sum_weights += weight;
		}

		int event = edge_count;
		if (edge_rate > 0.0)
		{
			const double draw = total_rate * unif_rand();
			event = static_cast<int>(std::upper_bound(cumulative_rates.begin(), cumulative_rates.end(),
			                                          draw) - cumulative_rates.begin());
		}
		if (event == edge_count)
		{
			refresh_gwish_precision(G, K, sigma.data(), Ds, b_star, dim);
		}
		else
		{
			update_gwish_edge(G, size_node.data(), K, sigma.data(), Ds, copyK.data(),
			                  index_row[event], index_col[event], b_star, dim);
			graph_changed = true;
		}
		report_mcmc_progress(step + 1, iteration, progress_interval);
	}
	PutRNGstate();

	for (int ij = 0; ij < matrix_size; ++ij)
		K_hat[ij] /= sum_weights;
	return sum_weights;
}

static bool has_movable_edge(const double g_prior[], int dim)
{
	for (int j = 1; j < dim; ++j)
		for (int i = 0; i < j; ++i)
		{
			const double prior = g_prior[j * dim + i];
			if (prior != 0.0 && prior != 1.0)
				return true;
		}
	return false;
}

static void sample_fixed_ggm_precision(int iteration, int burn_in, int G[], double Ts[],
                                       double K[], int dim, double threshold, double b_star,
                                       double K_hat[], int print_percent)
{
	int matrix_size = dim * dim, one = 1;
	vector<double> sigma(matrix_size), sigma_start(matrix_size), inv_C(matrix_size);
	vector<double> beta_star(dim), sigma_i(dim), neighbor_rhs(dim), neighbor_covariance(matrix_size);
	vector<int> size_node(dim, 0), neighbors(dim);
	for (int j = 0; j < dim; ++j)
		for (int i = 0; i < dim; ++i)
			size_node[j] += G[j * dim + i];

	std::fill_n(K_hat, matrix_size, 0.0);
	double mean_weight = 1.0 / (iteration - burn_in);
	const int progress_interval = mcmc_progress_interval(iteration, print_percent);

	GetRNGstate();
	for (int step = 0; step < iteration; ++step)
	{
		if (step % 1024 == 0)
		{
			PutRNGstate();
			R_CheckUserInterrupt();
			GetRNGstate();
		}
		rgwish_sigma_real(G, size_node.data(), Ts, K, sigma.data(), b_star, dim, threshold,
		                  sigma_start.data(), inv_C.data(), beta_star.data(), sigma_i.data(),
		                  neighbor_rhs, neighbor_covariance, neighbors);
		if (step >= burn_in)
			F77_NAME(daxpy)(&matrix_size, &mean_weight, K, &one, K_hat, &one);

		report_mcmc_progress(step + 1, iteration, progress_interval);
	}
	PutRNGstate();
}

static int select_ggm_batch(const vector<double> &cumulative_rates, int jump, int selectable,
                            vector<int> &selected)
{
	const double total = cumulative_rates.back();
	const double upper = std::nextafter(total, 0.0);
	const int target = std::min(jump, selectable);
	const long long attempts = 1 + 200LL * target;
	int count = 0;
	for (long long draw = 0; draw < attempts && count < target; ++draw)
	{
		const double value = std::min(upper, total * unif_rand());
		const int edge = static_cast<int>(std::upper_bound(cumulative_rates.begin(),
		                                                   cumulative_rates.end(), value)
		                                  - cumulative_rates.begin());
		if (std::find(selected.begin(), selected.begin() + count, edge) == selected.begin() + count)
			selected[count++] = edge;
	}
	return count;
}

template <typename RecordGraph>
static double run_ggm_multi_batches(int iteration, int burn_in, int G[], const double g_prior[],
                                    double Ts[], double K[], int dim, double threshold,
                                    double K_hat[], double b, double b_star, const double Ds[],
                                    int jump, int print_percent, RecordGraph record_graph)
{
	if (jump < 1)
		Rf_error("The Gaussian batch size must be positive");
	const int matrix_size = dim * dim;
	vector<double> sigma(matrix_size), sigma_start(matrix_size), inv_C(matrix_size);
	vector<double> beta_star(dim), sigma_i(dim), neighbor_rhs(dim), neighbor_covariance(matrix_size);
	vector<int> size_node(dim, 0), neighbors(dim), index_row, index_col;
	vector<double> log_prior_odds;
	for (int j = 1; j < dim; ++j)
		for (int i = 0; i < j; ++i)
		{
			const int ij = j * dim + i;
			const double prior = g_prior[ij];
			if (prior > 0.0 && prior < 1.0)
			{
				index_row.push_back(i);
				index_col.push_back(j);
				log_prior_odds.push_back(std::log(prior) - std::log1p(-prior));
			}
			size_node[i] += G[ij];
			size_node[j] += G[ij];
		}
	if (!invert_gwish_precision(K, sigma.data(), dim))
		Rf_error("Could not invert the starting Gaussian precision matrix");

	const int edge_count = static_cast<int>(index_row.size());
	if (edge_count == 0)
		Rf_error("No movable Gaussian edges have a valid prior");
	vector<double> cumulative_rates(edge_count), log_graph_ratios(edge_count);
	vector<int> selected(std::min(jump, edge_count));
	const auto normalizer_ratios = ggm_birth_normalizer_ratios(dim, b);
	const int progress_interval = mcmc_progress_interval(iteration, print_percent);
	std::fill_n(K_hat, matrix_size, 0.0);
	double max_log_weight = R_NegInf, scaled_weight_sum = 0.0;

	R_CheckUserInterrupt();
	GetRNGstate();
	for (int step = 0; step < iteration; ++step)
	{
		if (step > 0 && step % 1024 == 0)
		{
			PutRNGstate();
			R_CheckUserInterrupt();
			GetRNGstate();
		}
		ggm_graph_log_ratios(log_graph_ratios, normalizer_ratios, log_prior_odds, G, dim, index_row, index_col);
		ggm_edge_log_rates(cumulative_rates.data(), log_graph_ratios.data(), G, size_node.data(),
		                   index_row.data(), index_col.data(), edge_count, Ds, sigma.data(), K, dim);
		double max_log_rate = R_NegInf;
		for (double log_rate : cumulative_rates)
		{
			if (!(log_rate <= 0.0))
			{
				PutRNGstate();
				Rf_error("Could not compute a Gaussian birth or death log rate");
			}
			max_log_rate = std::max(max_log_rate, log_rate);
		}
		if (!std::isfinite(max_log_rate))
		{
			PutRNGstate();
			Rf_error("No positive Gaussian birth or death rates in this batch");
		}

		double shifted_sum = 0.0;
		int selectable = 0;
		for (double &log_rate : cumulative_rates)
		{
			const double sum = shifted_sum + std::exp(log_rate - max_log_rate);
			selectable += sum > shifted_sum;
			shifted_sum = sum;
			log_rate = shifted_sum;
		}
		const int batch_size = select_ggm_batch(cumulative_rates, jump, selectable, selected);
		if (step >= burn_in)
		{
			const double log_weight = -max_log_rate - std::log(shifted_sum);
			const double scale = std::max(max_log_weight, log_weight);
			const double previous = scaled_weight_sum * std::exp(max_log_weight - scale);
			const double added = std::exp(log_weight - scale);
			scaled_weight_sum = previous + added;
			max_log_weight = scale;

			// Keep a weighted mean so large weights and precision entries never
			// have to be multiplied before normalization.
			const double previous_fraction = previous / scaled_weight_sum;
			const double added_fraction = added / scaled_weight_sum;
			for (int ij = 0; ij < matrix_size; ++ij)
				K_hat[ij] = previous_fraction * K_hat[ij] + added_fraction * K[ij];
			record_graph(step - burn_in, log_weight, previous_fraction, added_fraction);
		}

		for (int batch_edge = 0; batch_edge < batch_size; ++batch_edge)
		{
			const int edge = selected[batch_edge];
			const int i = index_row[edge], j = index_col[edge];
			const int ij = j * dim + i;
			G[ij] = G[i * dim + j] = 1 - G[ij];
			const int degree_change = G[ij] ? 1 : -1;
			size_node[i] += degree_change;
			size_node[j] += degree_change;
		}
		rgwish_sigma_real(G, size_node.data(), Ts, K, sigma.data(), b_star, dim, threshold,
		                  sigma_start.data(), inv_C.data(), beta_star.data(), sigma_i.data(),
		                  neighbor_rhs, neighbor_covariance, neighbors);
		report_mcmc_progress(step + 1, iteration, progress_interval);
	}
	PutRNGstate();

	const double max_log_total = std::log(std::numeric_limits<double>::max());
	// Include the total mass, since aggregating individually representable
	// weights can overflow as well.
	return max_log_weight >= max_log_total - std::log(scaled_weight_sum) ? max_log_weight : 0.0;
}

extern "C" {

void ggm_bdmcmc_ma_real(int *iter, int *burnin, int G[], double g_prior[], double[],
                        double K[], int *p, double*, double K_hat[],
                        double p_links[], double *b, double *b_star, double Ds[], int *print)
{
	const int matrix_size = *p * *p;
	std::fill_n(p_links, matrix_size, 0.0);
	auto record_graph = [&](int, double weight)
	{
		for (int ij = 0; ij < matrix_size; ++ij)
			if (G[ij])
				p_links[ij] += weight;
	};
	const double sum_weights = run_ggm_bdmcmc(*iter, *burnin, G, g_prior, K, *p, K_hat,
	                                          *b, *b_star, Ds, *print, record_graph);
	for (int ij = 0; ij < matrix_size; ++ij)
		p_links[ij] /= sum_weights;
}

void ggm_bdmcmc_map_real(int *iter, int *burnin, int G[], double g_prior[], double[],
                         double K[], int *p, double*, int all_graphs[],
                         double all_weights[], double K_hat[], char *sample_graphs[],
                         double graph_weights[], int *size_sample_g, double *b, double *b_star,
                         double Ds[], int *print)
{
	const int dim = *p;
	string graph(dim * (dim - 1) / 2, '0');
	std::unordered_map<string, int> graph_indices;
	*size_sample_g = 0;
	auto record_graph = [&](int sample, double weight)
	{
		int edge = 0;
		for (int j = 1; j < dim; ++j)
			for (int i = 0; i < j; ++i)
				graph[edge++] = G[j * dim + i] + '0';

		const auto entry = graph_indices.emplace(graph, *size_sample_g);
		const int index = entry.first->second;
		if (entry.second)
		{
			memcpy(sample_graphs[index], graph.c_str(), graph.size() + 1);
			graph_weights[index] = 0.0;
			++*size_sample_g;
		}
		graph_weights[index] += weight;
		all_graphs[sample] = index;
		all_weights[sample] = weight;
	};
	run_ggm_bdmcmc(*iter, *burnin, G, g_prior, K, dim, K_hat, *b, *b_star, Ds, *print, record_graph);
}

// Keep the registered integer-shape entry points available to existing callers.
void ggm_bdmcmc_ma(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                   double K[], int *p, double *threshold, double K_hat[],
                   double p_links[], int *b, int *b_star, double Ds[], int *print)
{
	double prior_shape = *b, posterior_shape = *b_star;
	ggm_bdmcmc_ma_real(iter, burnin, G, g_prior, Ts, K, p, threshold, K_hat, p_links,
	                   &prior_shape, &posterior_shape, Ds, print);
}

void ggm_bdmcmc_map(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                    double K[], int *p, double *threshold, int all_graphs[],
                    double all_weights[], double K_hat[], char *sample_graphs[],
                    double graph_weights[], int *size_sample_g, int *b, int *b_star,
                    double Ds[], int *print)
{
	double prior_shape = *b, posterior_shape = *b_star;
	ggm_bdmcmc_map_real(iter, burnin, G, g_prior, Ts, K, p, threshold, all_graphs,
	                    all_weights, K_hat, sample_graphs, graph_weights, size_sample_g,
	                    &prior_shape, &posterior_shape, Ds, print);
}

// Gaussian BDMCMC with simultaneous edge flips.
void ggm_bdmcmc_ma_multi_update_real(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                                    double K[], int *p, double *threshold, double K_hat[], double p_links[],
                                    double *b, double *b_star, double Ds[], int *multi_update, int *print)
{
	if (*burnin < 0 || *burnin >= *iter)
		Rf_error("Gaussian multi-edge BDMCMC requires 0 <= burnin < iter");

	const int matrix_size = *p * *p;
	if (!has_movable_edge(g_prior, *p))
	{
		sample_fixed_ggm_precision(*iter, *burnin, G, Ts, K, *p, *threshold, *b_star, K_hat, *print);
		std::copy_n(G, matrix_size, p_links);
		return;
	}

	std::fill_n(p_links, matrix_size, 0.0);
	auto record_graph = [&](int, double, double previous, double added)
	{
		for (int ij = 0; ij < matrix_size; ++ij)
			p_links[ij] = previous * p_links[ij] + added * G[ij];
	};
	run_ggm_multi_batches(*iter, *burnin, G, g_prior, Ts, K, *p, *threshold, K_hat,
	                      *b, *b_star, Ds, *multi_update, *print, record_graph);
}

void ggm_bdmcmc_map_multi_update_scaled_real(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                                            double K[], int *p, double *threshold, int all_graphs[],
                                            double all_weights[], double K_hat[], char *sample_graphs[],
                                            double graph_weights[], int *size_sample_g, int *counter_all_g,
                                            double *b, double *b_star, double Ds[], int *multi_update, int *print,
                                            double *log_weight_scale, double log_all_weights[])
{
	if (*burnin < 0 || *burnin >= *iter)
		Rf_error("Gaussian multi-edge BDMCMC requires 0 <= burnin < iter");

	const int dim = *p, retained = *iter - *burnin;
	if (!has_movable_edge(g_prior, dim))
	{
		sample_fixed_ggm_precision(*iter, *burnin, G, Ts, K, dim, *threshold, *b_star, K_hat, *print);
		int edge = 0;
		for (int j = 1; j < dim; ++j)
			for (int i = 0; i < j; ++i)
				sample_graphs[0][edge++] = G[j * dim + i] + '0';
		sample_graphs[0][edge] = '\0';
		std::fill_n(all_graphs, retained, 0);
		std::fill_n(all_weights, retained, 1.0);
		if (log_all_weights)
			std::fill_n(log_all_weights, retained, 0.0);
		graph_weights[0] = retained;
		*size_sample_g = 1;
		*counter_all_g = retained;
		*log_weight_scale = 0.0;
		return;
	}

	string graph(dim * (dim - 1) / 2, '0');
	std::unordered_map<string, int> graph_indices;
	*size_sample_g = 0;
	auto record_graph = [&](int sample, double log_weight, double, double)
	{
		int edge = 0;
		for (int j = 1; j < dim; ++j)
			for (int i = 0; i < j; ++i)
				graph[edge++] = G[j * dim + i] + '0';

		const auto entry = graph_indices.emplace(graph, *size_sample_g);
		const int index = entry.first->second;
		if (entry.second)
		{
			memcpy(sample_graphs[index], graph.c_str(), graph.size() + 1);
			graph_weights[index] = 0.0;
			++*size_sample_g;
		}
		all_graphs[sample] = index;
		all_weights[sample] = log_weight;
	};
	const double scale = run_ggm_multi_batches(*iter, *burnin, G, g_prior, Ts, K, dim, *threshold,
	                                           K_hat, *b, *b_star, Ds, *multi_update, *print, record_graph);
	*log_weight_scale = scale;
	*counter_all_g = retained;
	if (log_all_weights)
		std::copy_n(all_weights, retained, log_all_weights);
	for (int sample = 0; sample < retained; ++sample)
	{
		all_weights[sample] = std::exp(all_weights[sample] - scale);
		graph_weights[all_graphs[sample]] += all_weights[sample];
	}
}

// Keep the registered integer-shape entry points available to existing callers.
void ggm_bdmcmc_ma_multi_update(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                               double K[], int *p, double *threshold, double K_hat[], double p_links[],
                               int *b, int *b_star, double Ds[], int *multi_update, int *print)
{
	double prior_shape = *b, posterior_shape = *b_star;
	ggm_bdmcmc_ma_multi_update_real(iter, burnin, G, g_prior, Ts, K, p, threshold, K_hat, p_links,
	                                &prior_shape, &posterior_shape, Ds, multi_update, print);
}

void ggm_bdmcmc_map_multi_update_scaled(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                                       double K[], int *p, double *threshold, int all_graphs[],
                                       double all_weights[], double K_hat[], char *sample_graphs[],
                                       double graph_weights[], int *size_sample_g, int *counter_all_g,
                                       int *b, int *b_star, double Ds[], int *multi_update, int *print,
                                       double *log_weight_scale, double log_all_weights[])
{
	double prior_shape = *b, posterior_shape = *b_star;
	ggm_bdmcmc_map_multi_update_scaled_real(iter, burnin, G, g_prior, Ts, K, p, threshold, all_graphs,
	                                        all_weights, K_hat, sample_graphs, graph_weights, size_sample_g,
	                                        counter_all_g, &prior_shape, &posterior_shape, Ds, multi_update,
	                                        print, log_weight_scale, log_all_weights);
}

// Preserve the registered signature for callers that only need relative weights.
void ggm_bdmcmc_map_multi_update(int *iter, int *burnin, int G[], double g_prior[], double Ts[],
                                double K[], int *p, double *threshold, int all_graphs[],
                                double all_weights[], double K_hat[], char *sample_graphs[],
                                double graph_weights[], int *size_sample_g, int *counter_all_g,
                                int *b, int *b_star, double Ds[], int *multi_update, int *print)
{
	double scale = 0.0;
	ggm_bdmcmc_map_multi_update_scaled(iter, burnin, G, g_prior, Ts, K, p, threshold, all_graphs,
	                                    all_weights, K_hat, sample_graphs, graph_weights, size_sample_g,
	                                    counter_all_g, b, b_star, Ds, multi_update, print, &scale, nullptr);
}

} // extern "C"
