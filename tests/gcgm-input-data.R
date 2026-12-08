library(BDgraph)

data <- cbind(1:8, c(3:8, 1:2), c(8, 1:7))
discrete <- rep(1, ncol(data))
mixed <- c(0, 1, 0)
sim <- structure(list(data = data, not.cont = mixed), class = "sim")

set.seed(36)
input <- get_S_n_p(data, method = "gcgm", n = nrow(data), not.cont = discrete)
stopifnot(identical(input$method, "gcgm"), identical(input$data, data),
          identical(input$not.cont, discrete),
          all(is.finite(input$S)), isTRUE(all.equal(input$S, crossprod(input$Z))))
stopifnot(identical(get_S_n_p(sim, method = "gcgm", n = NULL)$not.cont, mixed),
          identical(get_S_n_p(sim, method = "gcgm", n = NULL,
                              not.cont = discrete)$not.cont, discrete))

error_message <- tryCatch(get_S_n_p(data, method = "gcgm", n = nrow(data) + 1L),
                          error = conditionMessage)
stopifnot(grepl("must match the number of rows", error_message, fixed = TRUE))

symmetric_data <- rbind(c(0, 1, 2), c(1, 0, 1), c(2, 1, 0))
set.seed(36)
fit <- bdgraph(symmetric_data, method = "gcgm", algorithm = "bdmcmc", jump = 1L,
               not.cont = discrete, iter = 30L, burnin = 15L, cores = 1L, verbose = FALSE)
stopifnot(identical(fit$data, symmetric_data), identical(fit$method, "gcgm"),
          all(is.finite(fit$K_hat)))
