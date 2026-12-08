library(BDgraph)

# The same fit can retain graph weights or cumulative edge probabilities.
# With either representation, an edge just above 0.5 qualifies for selection.
probability <- 0.5003
links <- matrix(0, 3, 3)
links[1L, 2L] <- probability
averaged <- structure(list(p_links = links), class = "bdgraph")
recorded <- structure(list(last_graph = matrix(0, 3, 3),
                           sample_graphs = c("000", "100"),
                           graph_weights = c(1 - probability, probability)),
                      class = "bdgraph")

for (fit in list(averaged, recorded)) {
    result <- summary(fit, vis = FALSE)
    stopifnot(result$selected_g[1L, 2L] == 1,
              result$p_links[1L, 2L] == 0.5,
              summary(fit, round = 5, vis = FALSE)$p_links[1L, 2L] == probability)
}
stopifnot(identical(capture.output(print(averaged)), capture.output(print(recorded))))
