library(BDgraph)

# The first two variables are identical and the third is independent of them.
a <- rep(0:1, each = 40L)
b <- rep(rep(0:1, each = 20L), 2L)
observations <- cbind(first = a, second = a, third = b)
labels <- colnames(observations)
expected <- matrix(0, 3L, 3L, dimnames = list(labels, labels))
expected[1L, 2L] <- expected[2L, 1L] <- 1

for (method in c("dgm", "dgm-binary")) {
    for (operator in c("or", "and")) {
        quiet <- capture.output(fit <- bdgraph.mpl(
            observations, method = method, algorithm = "hc", operator = operator,
            cores = 1L, verbose = FALSE
        ))
        stopifnot(length(quiet) == 0L, identical(fit$selected_graph, expected),
                  identical(select(fit), expected),
                  identical(summary(fit, vis = FALSE)$selected_g, expected),
                  identical(compare(fit, expected)[1:4, 2L],
                            compare(expected, expected)[1:4, 2L]))
    }

    set.seed(18L)
    warm <- bdgraph.mpl(observations, method = method, g.start = fit, iter = 3L,
                        burnin = 0L, save = TRUE, cores = 1L, verbose = FALSE)
    set.seed(18L)
    explicit <- bdgraph.mpl(observations, method = method, g.start = expected, iter = 3L,
                            burnin = 0L, save = TRUE, cores = 1L, verbose = FALSE)
    stopifnot(identical(warm, explicit))
}

progress <- capture.output(reported <- bdgraph.mpl(
    observations, method = "dgm-binary", algorithm = "hc", cores = 1L, verbose = TRUE
))
stopifnot(any(grepl("Local search", progress)), any(grepl("Global search", progress)),
          identical(reported$selected_graph, expected),
          any(grepl("Adjacency matrix", capture.output(print(reported)))))

grDevices::pdf(file = NULL)
plot(reported)
invisible(grDevices::dev.off())
