library(BDgraph)

n <- 20L
p <- 4L
set.seed(2026L)
observations <- matrix(rpois(n * p, lambda = 2), nrow = n, ncol = p)

fit_dw <- function(cores, save) {
    set.seed(738L)
    fit <- bdgraph.dw(
        observations, q = rep(0.55, p), beta = rep(1.3, p),
        iter = 25L, burnin = 10L, jump = 1L, cores = cores,
        save = save, verbose = FALSE
    )
    list(fit = fit, seed = .Random.seed)
}

for (save in c(FALSE, TRUE)) {
    one_core <- fit_dw(1L, save)
    two_cores <- fit_dw(2L, save)
    repeated <- fit_dw(2L, save)

    stopifnot(identical(one_core, two_cores), identical(two_cores, repeated),
              all(is.finite(one_core$fit$K_hat)), all(is.finite(one_core$fit$last_K)))
}
