source("R/thresholding.R"); source("R/convexgt.R"); source("R/nonconvexgt.R"); source("R/sim_setup.R")

args <- commandArgs(trailingOnly = TRUE)
type <- if (length(args) >= 1) args[1] else "banded"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 1
stopifnot(type %in% c("banded", "ar1", "block"))

res <- init_sim(type, p = 400, n = 100, n_rep = 100, lambda = 0.1, n_cores = n_cores)

# Store results

dir.create("results", showWarnings = FALSE)
saveRDS(res, sprintf("results/init_%s.rds", type))
