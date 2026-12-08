// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - |
//    Copyright (C) 2012 - 2022  Reza Mohammadi                                |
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
#include "copula.h"

#include <Rinternals.h>

static constexpr double tgm_refresh_rate = 1.0;

struct TgmInterrupt {};

static void check_tgm_interrupt(SEXP continuation)
{
    // Save the draws so far before an interrupt can leave the sampler.
    PutRNGstate();
    R_UnwindProtect(
        [](void *) -> SEXP { R_CheckUserInterrupt(); return R_NilValue; },
        nullptr,
        [](void *, Rboolean jumping) { if (jumping) throw TgmInterrupt{}; },
        nullptr, continuation);
    GetRNGstate();
}

template <typename Sampler>
static void run_interruptible_tgm(int iteration, int burn_in, Sampler sample)
{
    if (burn_in < 0 || burn_in >= iteration)
        Rf_error("Student-t BDMCMC requires 0 <= burnin < iter");

    R_CheckUserInterrupt();
    SEXP continuation = PROTECT(R_MakeUnwindCont());
    bool interrupted = false;
    try
    {
        sample(continuation);
    }
    catch (const TgmInterrupt &)
    {
        interrupted = true;
    }
    // Resume R's interrupt after C++ has destroyed the sampler's scratch storage.
    if (interrupted)
        R_ContinueUnwind(continuation);
    UNPROTECT(1);
}

template <typename RecordGraph>
static double run_tgm_bdmcmc(int iteration, int burn_in, int G[], double g_prior[], double K[],
                             int dim, double threshold, double K_hat[], int b, int b_star,
                             int print_percent, double D[], double Ds[], double Ts[], double data[],
                             int n, double nu, double mu[], double tu[], SEXP continuation,
                             RecordGraph record_graph)
{
    int matrix_size = dim * dim, one = 1;
    const int progress_interval = mcmc_progress_interval(iteration, print_percent);

    vector<double> sigma_start(matrix_size), inv_C(matrix_size), beta_star(dim), sigma_i(dim);
    vector<double> sigma_start_N_i(dim), sigma_N_i(matrix_size);
    vector<int> N_i(dim);
    vector<double> S(matrix_size), inv_Ds(matrix_size), copy_Ds(matrix_size), Dsijj(matrix_size);
    vector<double> sigma(matrix_size), copyK(K, K + matrix_size);
    inverse(copyK.data(), sigma.data(), &dim);

    vector<int> size_node(dim, 0), index_row, index_col;
    vector<double> log_prior_odds(matrix_size);
    for (int j = 0; j < dim; ++j)
    {
        for (int i = 0; i < dim; ++i)
            size_node[j] += G[j * dim + i];
        for (int i = 0; i < j; ++i)
        {
            const int ij = j * dim + i;
            const double prior = g_prior[ij];
            if (prior != 0.0 && prior != 1.0)
            {
                index_row.push_back(i);
                index_col.push_back(j);
                log_prior_odds[ij] = log(prior / (1.0 - prior));
            }
        }
    }

    int edge_count = static_cast<int>(index_row.size());
    int event_count = edge_count + 1;
    vector<double> rates(event_count);
    rates[edge_count] = tgm_refresh_rate;
    double sum_weights = 0.0;

    GetRNGstate();
    for (int step = 0; step < iteration; ++step)
    {
        if (step > 0 && step % 1024 == 0)
            check_tgm_interrupt(continuation);

        get_Ds_tgm(data, D, mu, tu, Ds, S.data(), &n, &dim);
        if (edge_count > 0)
        {
            for (int j = 1; j < dim; ++j)
                for (int i = 0; i < j; ++i)
                {
                    const int ij = j * dim + i;
                    Dsijj[ij] = Ds[ij] * Ds[ij] / Ds[j * dim + j];
                }
            rates_bdmcmc_parallel(rates.data(), log_prior_odds.data(), G, index_row.data(),
                                   index_col.data(), &edge_count, Ds, Dsijj.data(), sigma.data(),
                                   K, &b, &dim);
        }

        int selected_event;
        double total_rate;
        select_edge(rates.data(), &selected_event, &total_rate, &event_count);

        // A refresh is an event even when it leaves the graph unchanged.
        if (step >= burn_in)
        {
            const double weight = 1.0 / total_rate;
            record_graph(step - burn_in, weight);
            F77_NAME(daxpy)(&matrix_size, &weight, K, &one, K_hat, &one);
            sum_weights += weight;
        }

        if (selected_event == edge_count)
        {
            get_Ts(Ds, Ts, inv_Ds.data(), copy_Ds.data(), &dim);
            rgwish_sigma(G, size_node.data(), Ts, K, sigma.data(), &b_star, &dim, &threshold,
                         sigma_start.data(), inv_C.data(), beta_star.data(), sigma_i.data(),
                         sigma_start_N_i, sigma_N_i, N_i);
            sample_tgm_scales(data, K, tu, mu, nu, n, dim);
            update_mu(data, mu, tu, &n, &dim);
        }
        else
        {
            update_gwish_edge(G, size_node.data(), K, sigma.data(), Ds, copyK.data(),
                              index_row[selected_event], index_col[selected_event], b_star, dim);
        }

        report_mcmc_progress(step + 1, iteration, progress_interval);
    }
    PutRNGstate();
    return sum_weights;
}

extern "C" {

void tgm_bdmcmc_ma(int *iter, int *burnin, int G[], double g_prior[], double K[],
                   int *p, double *threshold, double K_hat[], double p_links[],
                   int *b, int *b_star, int *print, double D[], double data[],
                   int *n, double *nu, double mu[], double tu[])
{
    run_interruptible_tgm(*iter, *burnin, [&](SEXP continuation) {
        const int dim = *p, matrix_size = dim * dim;
        vector<double> links(matrix_size, 0.0), precision(matrix_size, 0.0);
        vector<double> Ds(matrix_size), Ts(matrix_size);

        const double sum_weights = run_tgm_bdmcmc(
            *iter, *burnin, G, g_prior, K, dim, *threshold, precision.data(), *b, *b_star,
            *print, D, Ds.data(), Ts.data(), data, *n, *nu, mu, tu, continuation,
            [&](int, double weight) {
                #pragma omp parallel for
                for (int i = 0; i < matrix_size; ++i)
                    if (G[i])
                        links[i] += weight;
            });

        #pragma omp parallel for
        for (int i = 0; i < matrix_size; ++i)
        {
            p_links[i] = links[i] / sum_weights;
            K_hat[i] = precision[i] / sum_weights;
        }
    });
}

void tgm_bdmcmc_map(int *iter, int *burnin, int G[], double g_prior[], double Ts[], double K[],
                    int *p, double *threshold, int all_graphs[], double all_weights[], double K_hat[],
                    char *sample_graphs[], double graph_weights[], int *size_sample_g,
                    int *b, int *b_star, double D[], double Ds[], int *print,
                    double data[], int *n, double *nu, double mu[], double tu[])
{
    run_interruptible_tgm(*iter, *burnin, [&](SEXP continuation) {
        const int dim = *p, matrix_size = dim * dim;
        const int graph_size = dim * (dim - 1) / 2;
        const int retained = *iter - *burnin;
        int graph_count = *size_sample_g;
        vector<string> saved_graphs(retained);
        string graph(graph_size, '0');

        const double sum_weights = run_tgm_bdmcmc(
            *iter, *burnin, G, g_prior, K, dim, *threshold, K_hat, *b, *b_star, *print,
            D, Ds, Ts, data, *n, *nu, mu, tu, continuation, [&](int record, double weight) {
                int edge = 0;
                for (int j = 1; j < dim; ++j)
                    for (int i = 0; i < j; ++i)
                        graph[edge++] = G[j * dim + i] + '0';

                const auto end = saved_graphs.begin() + graph_count;
                const int index = static_cast<int>(std::find(saved_graphs.begin(), end, graph) -
                                                   saved_graphs.begin());
                if (index == graph_count)
                {
                    saved_graphs[index] = graph;
                    graph_weights[index] = 0.0;
                    ++graph_count;
                }
                graph_weights[index] += weight;
                all_graphs[record] = index;
                all_weights[record] = weight;
            });

        #pragma omp parallel for
        for (int i = 0; i < retained; ++i)
        {
            saved_graphs[i].copy(sample_graphs[i], graph_size, 0);
            sample_graphs[i][graph_size] = '\0';
        }
        *size_sample_g = graph_count;

        #pragma omp parallel for
        for (int i = 0; i < matrix_size; ++i)
            K_hat[i] /= sum_weights;
    });
}

} // extern "C"
