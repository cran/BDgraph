library(BDgraph)

observations <- cbind(c(3, 2, 1, 0, 3, 2, 1, 0), c(7, 5, 6, 2, 1, 8, 3, 4) / 8,
                     c(1, 4, 8, 7, 3, 2, 5, 6) / 8)
configurations <- rbind(
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("bdmcmc", "bd-dmh"),
                jump = c(1L, 2L), stringsAsFactors = FALSE),
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("rjmcmc", "rj-dmh"),
                jump = 1L, stringsAsFactors = FALSE),
    data.frame(method = "tgm", algorithm = "bdmcmc", jump = 1L)
)

fit <- function(configuration, iter = 20L, burnin = 19L, save = TRUE) {
    set.seed(21L)
    invisible(capture.output(result <- bdgraph(
        observations, method = configuration$method, algorithm = configuration$algorithm,
        jump = configuration$jump, iter = iter, burnin = burnin, not.cont = c(1L, 0L, 0L),
        cores = 1L, verbose = FALSE, save = save
    )))
    result
}

for (i in seq_len(nrow(configurations))) {
    configuration <- configurations[i, ]
    error_message <- tryCatch(fit(configuration, burnin = 20L), error = conditionMessage)
    stopifnot(is.character(error_message),
              grepl("at least one retained iteration", error_message, fixed = TRUE))

    saved <- fit(configuration)
    stopifnot(all(is.finite(saved$K_hat)), length(saved$all_graphs) == 1L,
              length(saved$all_weights) == 1L, is.finite(saved$all_weights),
              saved$all_weights > 0)

    # Exercise the saved path for Gaussian copula reversible jump DMH.
    if (configuration$method == "gcgm" && configuration$algorithm == "rj-dmh")
        next

    compact <- fit(configuration, save = FALSE)
    stopifnot(all(is.finite(compact$K_hat)))

    counts_edge_flips <- configuration$jump > 1L &&
        (configuration$method == "gcgm" || configuration$algorithm == "bd-dmh")
    if (counts_edge_flips) {
        before <- fit(configuration, iter = 19L, burnin = 0L, save = FALSE)
        upper <- upper.tri(before$last_graph)
        expected_graph <- paste0(before$last_graph[upper], collapse = "")
        stopifnot(all(saved$all_graphs == 1L),
                  identical(saved$sample_graphs[saved$all_graphs], expected_graph),
                  isTRUE(all.equal(plinks(compact, round = Inf)[upper],
                                   before$last_graph[upper], tolerance = 1e-12)),
                  isTRUE(all.equal(unname(saved$K_hat), before$last_K, tolerance = 1e-12)),
                  isTRUE(all.equal(saved$K_hat, compact$K_hat, tolerance = 1e-12)),
                  identical(saved$last_graph, compact$last_graph),
                  sum((saved$last_graph != before$last_graph)[upper]) == 1L)
    }
}

# RJMCMC normalizes summaries by the same retained count used by the sampler.
rjmcmc <- list(method = "ggm", algorithm = "rjmcmc", jump = 1L)
for (save in c(FALSE, TRUE)) {
    integer_fit <- fit(rjmcmc, iter = 20L, burnin = 0L, save = save)
    fractional_fit <- fit(rjmcmc, iter = 20.5, burnin = 0.25, save = save)
    stopifnot(identical(integer_fit, fractional_fit))
}
