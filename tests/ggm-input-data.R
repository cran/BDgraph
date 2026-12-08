library(BDgraph)

x <- cbind(c(1, 2, -1, 3, 0, 2), c(2, -2, 0, 0, 2, 3), c(0, 1, 2, 2, -1, 1))
n <- nrow(x)
scatter <- crossprod(x)
labeled_scatter <- scatter
colnames(labeled_scatter) <- c("a", "b", "c")

raw_input <- get_S_n_p(x, method = "ggm", n = NULL)
scatter_input <- get_S_n_p(labeled_scatter, method = "ggm", n = n)
stopifnot(identical(raw_input$n, n), identical(raw_input$S, scatter),
          identical(scatter_input$n, n), identical(scatter_input$S, labeled_scatter))

wrong_n <- tryCatch(get_S_n_p(x, method = "ggm", n = n + 1L), error = conditionMessage)
missing_n <- tryCatch(get_S_n_p(labeled_scatter, method = "ggm", n = NULL),
                      error = conditionMessage)
stopifnot(grepl("must match the number of rows", wrong_n, fixed = TRUE),
          grepl("specify the number of observations", missing_n, fixed = TRUE))

empty_input <- get_S_n_p(matrix(numeric(), 0L, 3L), method = "ggm", n = 0L)
stopifnot(identical(empty_input$n, 0L), identical(empty_input$S, matrix(0, 3L, 3L)))

if (!is.na(detect_cores())) {
    fit <- function(data, n) {
        set.seed(432)
        bdgraph(data, n = n, method = "ggm", algorithm = "bdmcmc", jump = 1L,
                iter = 120L, burnin = 20L, cores = 1L, verbose = FALSE)
    }
    raw_fit <- fit(x, n)
    scatter_fit <- fit(labeled_scatter, n)
    stopifnot(isTRUE(all.equal(unname(raw_fit$K_hat), unname(scatter_fit$K_hat))),
              isTRUE(all.equal(unname(raw_fit$p_links), unname(scatter_fit$p_links))))
}
