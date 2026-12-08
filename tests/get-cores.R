library(BDgraph)

check_core_detection <- function() {
    detector <- getFromNamespace("detect_cores", "BDgraph")
    on.exit(utils::assignInNamespace("detect_cores", detector, "BDgraph"))

    utils::assignInNamespace("detect_cores", function() NA_integer_, "BDgraph")
    stopifnot(get_cores(verbose = FALSE) == 1L,
              get_cores("all", verbose = FALSE) == 1L,
              get_cores(2L, verbose = FALSE) == 2L)

    utils::assignInNamespace("detect_cores", function() 1L, "BDgraph")
    stopifnot(get_cores(verbose = FALSE) == 1L,
              get_cores(2L, verbose = FALSE) == 1L)
}

check_core_detection()
