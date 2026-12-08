#ifndef BDGRAPH_MPL_SAMPLER_H
#define BDGRAPH_MPL_SAMPLER_H

#include "util.h"

#include <cmath>

inline void validate_mpl_iterations(int iteration, int burn_in, int jump = 1)
{
	if (burn_in < 0 || burn_in >= iteration)
		Rf_error("Marginal pseudo-likelihood sampling requires 0 <= burnin < iter");
	if (jump < 1)
		Rf_error("The marginal pseudo-likelihood batch size must be positive");
}

inline int select_mpl_edges(const vector<double> &log_rates, int target, int selected[],
                            double &log_weight)
{
	double largest_log_rate = R_NegInf;
	for (double rate : log_rates)
	{
		if (!(rate <= 0.0))
		{
			PutRNGstate();
			Rf_error("Could not compute a marginal pseudo-likelihood birth or death rate");
		}
		largest_log_rate = std::max(largest_log_rate, rate);
	}
	if (largest_log_rate == R_NegInf)
	{
		// An absorbing graph has the entire posterior mass for this run.
		log_weight = 0.0;
		return 0;
	}

	vector<double> cumulative_rates(log_rates.size());
	double total = 0.0;
	int selectable = 0;
	for (size_t edge = 0; edge < log_rates.size(); ++edge)
	{
		const double updated = total + std::exp(log_rates[edge] - largest_log_rate);
		selectable += updated > total;
		total = updated;
		cumulative_rates[edge] = total;
	}

	log_weight = -(largest_log_rate + std::log(total));
	const double upper = std::nextafter(total, 0.0);
	target = std::min(target, selectable);
	int count = 0;
	for (long long draw = 0; draw < 1 + 200LL * target && count < target; ++draw)
	{
		const double value = std::min(upper, total * unif_rand());
		const int edge = static_cast<int>(std::upper_bound(cumulative_rates.begin(),
		                                                    cumulative_rates.end(), value)
		                                  - cumulative_rates.begin());
		if (std::find(selected, selected + count, edge) == selected + count)
			selected[count++] = edge;
	}
	return count;
}

inline void record_mpl_links(double log_weight, double &log_scale, double &sum_weights,
                             int G[], vector<double> &links)
{
	if (log_weight > log_scale)
	{
		const double factor = std::exp(log_scale - log_weight);
		for (double &link : links)
			link *= factor;
		sum_weights *= factor;
		log_scale = log_weight;
	}
	const double weight = std::exp(log_weight - log_scale);
	for (size_t edge = 0; edge < links.size(); ++edge)
		if (G[edge])
			links[edge] += weight;
	sum_weights += weight;
}

inline double finalize_mpl_weights(int count, const int all_graphs[], double all_weights[],
                                   int graph_count, double graph_weights[], double log_all_weights[])
{
	const double largest_log_weight = *std::max_element(all_weights, all_weights + count);
	const double max_log_total = std::log(std::numeric_limits<double>::max());
	double relative_total = 0.0;
	for (int i = 0; i < count; ++i)
		relative_total += std::exp(all_weights[i] - largest_log_weight);
	const double log_scale = largest_log_weight >= max_log_total - std::log(relative_total)
	                         ? largest_log_weight : 0.0;
	if (log_all_weights)
		std::copy_n(all_weights, count, log_all_weights);
	std::fill_n(graph_weights, graph_count, 0.0);
	for (int i = 0; i < count; ++i)
	{
		all_weights[i] = std::exp(all_weights[i] - log_scale);
		graph_weights[all_graphs[i]] += all_weights[i];
	}
	return log_scale;
}

inline int mpl_batch_target(int step, int iteration, int burn_in, int jump)
{
	const int boundary = step < burn_in ? burn_in : iteration;
	return std::min(jump, boundary - step);
}

#endif
