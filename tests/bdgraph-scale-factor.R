library(BDgraph)

fit_rj <- function(S, save) {
    set.seed(48L)
    invisible(capture.output(fit <- bdgraph(
        S, n = 18L, method = "ggm", algorithm = "rjmcmc", iter = 20L, burnin = 10L,
        cores = 1L, save = save, verbose = FALSE
    )))
    fit
}

# The posterior scale is positive definite despite its small reciprocal condition number.
S <- diag(c(1, 1e18, 1))
for (save in c(FALSE, TRUE)) {
    fit <- fit_rj(S, save)
    stopifnot(all(is.finite(fit$K_hat)), all(is.finite(plinks(fit))),
              all(is.finite(fit$last_K)), all(diag(chol(fit$last_K)) > 0))
}

stopifnot(inherits(try(fit_rj(diag(c(1, -2, 1)), save = FALSE), silent = TRUE), "try-error"))
