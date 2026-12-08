library(BDgraph)

data <- cbind(rep(0:1, 6), rep(0:2, 4), rep(0:1, each = 6))
fit <- function(iter, burnin, save, verbose, cores = 1L, g.prior = .2,
                g.start = "empty") {
    set.seed(16)
    bdgraph(data, method = "gcgm", algorithm = "bdmcmc", jump = 1L,
            iter = iter, burnin = burnin, g.prior = g.prior, g.start = g.start, cores = cores,
            save = save, verbose = verbose)
}

for (save in c(FALSE, TRUE)) {
    one_core <- fit(50L, 20L, save, FALSE, cores = 1L)
    two_cores <- fit(50L, 20L, save, FALSE, cores = 2L)
    stopifnot(identical(one_core, two_cores))
}

empty <- matrix(0, 3L, 3L)
one_edge <- empty
one_edge[1L, 2L] <- one_edge[2L, 1L] <- 1
for (fixed in list(empty, one_edge)) {
    compact <- fit(20L, 5L, FALSE, FALSE, g.prior = fixed)
    saved <- fit(20L, 5L, TRUE, FALSE, g.prior = fixed)
    upper <- upper.tri(fixed)
    stopifnot(all(compact$last_graph == fixed), all(saved$last_graph == fixed),
              identical(compact$K_hat, saved$K_hat), all(is.finite(saved$K_hat)),
              all(plinks(compact, round = Inf)[upper] == fixed[upper]),
              all(plinks(saved, round = Inf)[upper] == fixed[upper]),
              identical(saved$all_weights, rep(1, 15L)),
              length(saved$sample_graphs) == 1L, saved$graph_weights == 15)
}

rare_edge <- 1e-310 * one_edge
for (save in c(FALSE, TRUE)) {
    rare_fit <- fit(20L, 5L, save, FALSE, g.prior = rare_edge)
    stopifnot(all(is.finite(rare_fit$K_hat)))
    if (save) stopifnot(identical(rare_fit$all_weights, rep(1, 15L)))
}

previous_fit <- fit(20L, 5L, FALSE, FALSE, g.prior = one_edge)
stopifnot(abs(previous_fit$last_K[1L, 2L]) > 1e-8)
for (save in c(FALSE, TRUE)) {
    new_fit <- fit(1L, 0L, save, FALSE, g.prior = empty, g.start = previous_fit)
    stopifnot(all(new_fit$last_graph == empty),
              all(new_fit$K_hat[upper.tri(empty)] == 0))
}

data[3L, 1L] <- NA
set.seed(28)
input <- get_S_n_p(data, method = "gcgm", n = NULL, not.cont = c(0, 1, 1))
p <- input$p
D <- diag(p)
Ds <- D + input$S
invisible(get_cores(1L, verbose = FALSE))
updated <- .C("gcgm_bdmcmc_ma", 1L, 0L, integer(p * p),
              double(p * p), as.double(chol(solve(Ds))),
              as.double(D), as.integer(p), 1e-8, Z = as.double(input$Z),
              as.integer(input$R), as.integer(input$not.cont), as.integer(input$n),
              as.integer(input$gcgm_NA), double(p * p), double(p * p),
              3L, 3L + input$n, as.double(D), as.double(Ds), 0L, PACKAGE = "BDgraph")
updated_Z <- matrix(updated$Z, input$n, p)
stopifnot(is.finite(updated_Z[3L, 1L]), updated_Z[3L, 1L] != input$Z[3L, 1L],
          identical(updated_Z[-3L, 1L], input$Z[-3L, 1L]))

for (save in c(FALSE, TRUE)) {
    error_message <- tryCatch(fit(4L, 4L, save, FALSE), error = conditionMessage)
    stopifnot(grepl("at least one retained iteration", error_message, fixed = TRUE))

    progress <- capture.output(verbose_fit <- fit(4L, 2L, save, TRUE))
    quiet <- capture.output(quiet_fit <- fit(4L, 2L, save, FALSE))
    stopifnot(any(grepl("done", progress, fixed = TRUE)), length(quiet) == 0L,
              all(is.finite(quiet_fit$K_hat)), identical(verbose_fit, quiet_fit))
}
