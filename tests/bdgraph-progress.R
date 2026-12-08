library(BDgraph)

set.seed(56L)
observations <- matrix(rnorm(64L), 16L, 4L)
observations[, 1L] <- as.integer(cut(observations[, 1L], c(-Inf, -0.5, 0.5, Inf)))
p <- ncol(observations)
graph <- matrix(0, p, p)
graph[2L, 3L] <- graph[3L, 2L] <- 1

configurations <- rbind(
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("bdmcmc", "bd-dmh"),
                jump = c(1L, 2L), stringsAsFactors = FALSE),
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("rjmcmc", "rj-dmh"),
                jump = 1L, stringsAsFactors = FALSE),
    data.frame(method = "tgm", algorithm = "bdmcmc", jump = 1L)
)

fit_progress <- function(configuration, save, edge_prior = 0.5, verbose, iter = 5L) {
    args <- c(as.list(configuration), list(data = observations, save = save,
        g.start = graph, g.prior = edge_prior, iter = iter, burnin = 1L,
        not.cont = c(1L, 0L, 0L, 0L), cores = 1L))
    if (!missing(verbose)) args$verbose <- verbose

    set.seed(41L)
    output <- paste(capture.output(fit <- do.call(bdgraph, args)), collapse = "\n")
    marks <- regmatches(output, gregexpr("[0-9]+%->|\\bdone\\b", output, perl = TRUE))[[1L]]
    list(fit = fit, marks = marks)
}

every_iteration <- paste0(seq.int(20L, 80L, by = 20L), "%->")
for (i in seq_len(nrow(configurations))) {
    config <- configurations[i, ]
    for (save in c(FALSE, TRUE)) {
        # The legacy GCGM RJ-DMH averaging sampler has a separate native buffer bug.
        # Use a fixed graph to exercise its supported conditional sampling route.
        fixed <- config$method == "gcgm" && config$algorithm == "rj-dmh" && !save
        edge_prior <- if (fixed) graph else 0.5
        reported <- fit_progress(config, save, edge_prior)
        quiet <- fit_progress(config, save, edge_prior, verbose = FALSE)
        stopifnot(inherits(reported$fit, "bdgraph"), all(is.finite(reported$fit$K_hat)),
                  identical(reported$fit, quiet$fit), length(quiet$marks) == 0L,
                  sum(reported$marks == "done") == 1L,
                  identical(tail(reported$marks, 1L), "done"))

        marks <- head(reported$marks, -1L)
        counts_edges <- config$jump > 1L &&
            (config$method == "gcgm" || config$algorithm == "bd-dmh")
        if (counts_edges) {
            # The first batch stops at burn-in, after one edge update.
            steps <- match(marks, every_iteration)
            stopifnot(steps[1L] == 1L, !anyNA(steps), !is.unsorted(steps, strictly = TRUE))
            if (save) {
                fit <- reported$fit
                graphs <- strsplit(fit$sample_graphs[fit$all_graphs], "", fixed = TRUE)
                changes <- vapply(seq_len(length(graphs) - 1L), function(j) {
                    sum(graphs[[j]] != graphs[[j + 1L]])
                }, integer(1L))
                stopifnot(identical(steps, 1L + c(0L, cumsum(changes))))
            }
        } else {
            stopifnot(identical(marks, every_iteration))
        }
    }
}

rj <- subset(configurations, method == "ggm" & algorithm == "rjmcmc")
stopifnot(identical(fit_progress(rj, TRUE, verbose = 1)$marks, c(every_iteration, "done")),
          identical(fit_progress(rj, TRUE, verbose = 50)$marks, c("40%->", "80%->", "done")),
          identical(fit_progress(rj, TRUE, verbose = 100)$marks, "done"))

# A two-edge batch crosses the six-edge reporting boundary and ends at seven.
multi <- subset(configurations, method == "gcgm" & algorithm == "bdmcmc" & jump == 2L)
stopifnot(identical(fit_progress(multi, TRUE, verbose = 30, iter = 10L)$marks,
                    c("30%->", "70%->", "90%->", "done")))
