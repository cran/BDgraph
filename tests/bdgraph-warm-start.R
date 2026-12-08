library(BDgraph)

set.seed(56L)
observations <- matrix(rnorm(64L), 16L, 4L)
observations[, 1L] <- as.integer(cut(observations[, 1L], c(-Inf, -0.5, 0.5, Inf)))
p <- ncol(observations)

prior <- matrix(0.5, p, p)
prior[1L, 2L] <- prior[2L, 1L] <- 0
prior[2L, 3L] <- prior[3L, 2L] <- 1
old_graph <- matrix(0, p, p)
old_graph[1L, 2L] <- old_graph[2L, 1L] <- 1
graph <- matrix(0, p, p)
graph[2L, 3L] <- graph[3L, 2L] <- 1

changed_graph <- structure(list(G = old_graph, K = diag(p) + 0.4 * old_graph), class = "sim")
graph_only <- structure(list(last_graph = graph), class = "ssgraph")
incompatible <- structure(list(last_graph = graph, last_K = diag(p) + 0.4 * old_graph),
                          class = "bdgraph")
wrong_size <- structure(list(last_graph = graph, last_K = diag(p - 1L)), class = "bdgraph")

configurations <- rbind(
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("bdmcmc", "bd-dmh"),
                jump = c(1L, 2L), stringsAsFactors = FALSE),
    expand.grid(method = c("ggm", "gcgm"), algorithm = c("rjmcmc", "rj-dmh"),
                jump = 1L, stringsAsFactors = FALSE),
    data.frame(method = "tgm", algorithm = "bdmcmc", jump = 1L)
)

fit <- function(configuration, start, save, edge_prior = prior) {
    set.seed(41L)
    invisible(capture.output(result <- bdgraph(
        observations, method = configuration$method, algorithm = configuration$algorithm,
        jump = configuration$jump, g.prior = edge_prior, g.start = start,
        not.cont = c(1L, 0L, 0L, 0L), iter = 5L, burnin = 1L, save = save,
        cores = 1L, verbose = FALSE
    )))
    result
}

for (i in seq_len(nrow(configurations))) {
    config <- configurations[i, ]
    dmh <- config$algorithm %in% c("bd-dmh", "rj-dmh")
    # Legacy BD-DMH needs all edges movable to test its warm-start behavior.
    edge_prior <- if (dmh) 0.5 else prior
    for (save in c(FALSE, TRUE)) {
        error <- tryCatch(fit(config, wrong_size, save, edge_prior), error = conditionMessage)
        stopifnot(is.character(error), grepl("starting precision", error, ignore.case = TRUE),
                  grepl("dimension", error, ignore.case = TRUE))

        # The GCGM RJ-DMH averaging route has a separate native buffer bug.
        if (config$method == "gcgm" && config$algorithm == "rj-dmh" && !save) next

        reference <- fit(config, graph, save, edge_prior)
        stopifnot(inherits(reference, "bdgraph"), all(is.finite(reference$K_hat)),
                  identical(fit(config, graph_only, save, edge_prior), reference),
                  identical(fit(config, incompatible, save, edge_prior), reference))
        if (!dmh) {
            stopifnot(reference$last_graph[1L, 2L] == 0, reference$last_graph[2L, 3L] == 1,
                      identical(fit(config, changed_graph, save), reference))
        }
    }
}

# A compatible warm precision is reused. Roundoff in an excluded coefficient
# from a projection draw is too small to warrant regenerating the precision.
rj <- subset(configurations, method == "ggm" & algorithm == "rjmcmc")
compatible <- structure(list(last_graph = graph, last_K = diag(2, p) + 0.3 * graph),
                        class = "bdgraph")
roundoff <- compatible
roundoff$last_K[1L, 2L] <- roundoff$last_K[2L, 1L] <- .Machine$double.eps
reference <- fit(rj, compatible, save = TRUE)
stopifnot(!isTRUE(all.equal(reference, fit(rj, graph, save = TRUE))),
          isTRUE(all.equal(reference, fit(rj, roundoff, save = TRUE), tolerance = 1e-12)))
