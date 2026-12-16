source("R/thresholding.R"); source("R/convexgt.R"); source("R/nonconvexgt.R"); source("R/sim_setup.R")

args <- commandArgs(trailingOnly = TRUE)
type <- if (length(args) >= 1) args[1] else "banded"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 1
stopifnot(type %in% c("banded", "ar1", "block"))

p <- 400
n <- 100
n_rep <- 100
starts <- c("default", "sample", "rank", "huber", "median", "identity")
lambda_seq <- seq(0, 0.5, by = 0.01)

runs <- list()
for (i in starts) {
  g <- grid_convexgt(type = type, p = p, n = n, n_rep = n_rep, lambda_seq = lambda_seq,
                     rules = c("hard", "SCAD"), start = i, nearpd = (i == "default"),
                     n_cores = n_cores, epsilon = 1e-3)
  w <- grid_nonconvexgt(type = type, p = p, n = n, n_rep = n_rep, lambda_seq = lambda_seq,
                        rules = c("SCAD", "hard"), start = i, n_cores = n_cores, epsilon = 1e-3)
  runs[[length(runs) + 1]] <- list(method = "ConvexGT+", start = i, reps = g)
  runs[[length(runs) + 1]] <- list(method = "NonconvexGT+", start = i, reps = w)
}

# Determine max lambda which has at least one infeasible rep

lambda_max <- max(runs[[1]]$reps$lambda[runs[[1]]$reps$thr_infeasible == 1])

# Store results

dir.create("results", showWarnings = FALSE)
saveRDS(list(meta = list(type = type, p = p, n = n, n_rep = n_rep, seed = 42,
                         lambda_seq = lambda_seq, lambda_max = lambda_max, epsilon = 1e-3, starts = starts),
             runs = runs),
        sprintf("results/fig1_fig2_%s.rds", type))
