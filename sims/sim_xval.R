source("R/thresholding.R"); source("R/convexgt.R"); source("R/sim_setup.R")

args <- commandArgs(trailingOnly = TRUE)
type <- if (length(args) >= 1) args[1] else "banded"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 1
stopifnot(type %in% c("banded", "ar1", "block"))

configs <- expand.grid(n = c(100, 200, 400, 800), p = c(100, 400))

entries <- lapply(seq_len(nrow(configs)), function(i)
  xval_sim(type = type, p = configs$p[i], n = configs$n[i], n_rep = 100,
         rules = c("hard", "SCAD"), n_cores = n_cores, epsilon = 1e-3))

# Store results

dir.create("results", showWarnings = FALSE)
saveRDS(entries, sprintf("results/xval_%s.rds", type))
