library(mvtnorm)
library(parallel)
library(Matrix)

# Helper Functions

run_parallel <- function(X, f, n_cores = 1) {
  if (n_cores == 1) return(lapply(X, f))
  invisible(eapply(environment(f), force, all.names = TRUE))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl))
  clusterCall(cl, setwd, getwd())
  clusterEvalQ(cl, { source("R/thresholding.R"); source("R/convexgt.R"); source("R/nonconvexgt.R"); source("R/sim_setup.R") })
  parLapply(cl, X, f)
}

# PD Check

is_pd <- function(M) all(eigen(M, only.values = TRUE)$values > 0)

is_feasible <- function(M, epsilon) min(eigen(M, symmetric = TRUE, only.values = TRUE)$values) >= epsilon

nearpd_dist <- function(M) {
  if (is_pd(M)) return(0)
  norm(M - as.matrix(nearPD(M, base.matrix = TRUE)$mat), "F")
}

# Covariance models

make_ar1_sigma <- function(p, rho = 0.75) {
  rho^abs(outer(1:p, 1:p, "-"))
}

make_banded_sigma <- function(p) {
  lag <- abs(outer(1:p, 1:p, "-"))
  pmax(1 - lag / 10, 0)
}

make_block_sigma <- function(p, block_size = 20) {
  stopifnot(p %% block_size == 0)
  n_blocks <- p / block_size
  Sigma <- matrix(0, p, p)
  for (k in 1:n_blocks) {
    idx <- ((k - 1) * block_size + 1):(k * block_size)
    Sigma[idx, idx] <- 0.4
    if (k < n_blocks) {
      i_k <- max(idx)
      idx_next <- (k * block_size + 1):((k + 1) * block_size)
      Sigma[i_k, idx_next] <- Sigma[i_k, idx_next] + 0.4
      Sigma[idx_next, i_k] <- Sigma[idx_next, i_k] + 0.4
    }
  }
  diag(Sigma) <- 1
  Sigma
}

make_sigma <- function(type, p) {
  switch(type,
         ar1 = make_ar1_sigma(p),
         banded = make_banded_sigma(p),
         block = make_block_sigma(p),
         stop("type must be one of: banded, ar1, block"))
}

# Starting matrices

est_rank <- function(X) {
  R <- sin(pi / 2 * cor(X, method = "kendall")); diag(R) <- 1
  D <- apply(X, 2, mad)
  (R + t(R)) / 2 * outer(D, D)
}

est_huber <- function(X, K = 1, tol = 1e-10, max_iter = 200) {
  n <- nrow(X); p <- ncol(X); tau <- K * sqrt(n / log(p))
  huber_mean <- function(Y) {
    th <- apply(Y, 2, median)
    for (i in seq_len(max_iter)) {
      step <- colMeans(pmin(pmax(sweep(Y, 2, th), -tau), tau))
      th <- th + step
      if (max(abs(step)) < tol) break
    }
    th
  }
  iu <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  theta <- huber_mean(X[, iu[, 1], drop = FALSE] * X[, iu[, 2], drop = FALSE])
  mu <- huber_mean(X)
  M <- matrix(0, p, p); M[iu] <- theta; M <- M + t(M) - diag(diag(M))
  M - outer(mu, mu)
}

est_median <- function(X, L = 0.05) {
  n <- nrow(X); p <- ncol(X)
  divs <- which(n %% seq_len(n) == 0)
  M <- divs[which.min(abs(divs - (2 + L) * log(p)))]
  blk <- split(seq_len(n), rep(seq_len(M), each = n / M))
  med_of_means <- function(Y) apply(do.call(rbind, lapply(blk, function(i) colMeans(Y[i, , drop = FALSE]))), 2, median)
  iu <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  theta <- med_of_means(X[, iu[, 1], drop = FALSE] * X[, iu[, 2], drop = FALSE])
  mu <- med_of_means(X)
  S <- matrix(0, p, p); S[iu] <- theta; S <- S + t(S) - diag(diag(S))
  S - outer(mu, mu)
}

start_matrix <- function(X, start = c("default", "sample", "rank", "huber", "median", "identity")) {
  start <- match.arg(start)
  switch(start, default = NULL, sample = cov(X), rank = est_rank(X), huber = est_huber(X),
         median = est_median(X), identity = diag(ncol(X)))
}

# Table 1, Initialization Metrics

init_sim <- function(type, p = 400, n = 100, n_rep = 100, lambda = 0.1, epsilon = 1e-3,
                     max_iter = 5000, seed = 42, n_cores = 1) {

  set.seed(seed)
  Sigma <- make_sigma(type, p)
  X_list <- lapply(seq_len(n_rep), function(r) scale(rmvnorm(n, rep(0, p), Sigma)))
  S_list <- lapply(X_list, cov)

  tasks <- expand.grid(rep = seq_len(n_rep), rule = c("hard", "SCAD"), method = c("ConvexGT+", "NonconvexGT+"),
                       stringsAsFactors = FALSE)

  run_task <- function(i) {
    r <- tasks$rep[i]; rule <- tasks$rule[i]; method <- tasks$method[i]
    S <- S_list[[r]]; X <- X_list[[r]]
    st <- list(Sample = S, Rank = est_rank(X), Huber = est_huber(X), Median = est_median(X),
               L1ALM = l1_alm(S, lambda, epsilon), Identity = diag(p))
    fits <- lapply(st, function(x0) {
      f <- if (method == "ConvexGT+") {
        convexgt(S, thresh = thresh_rules[[rule]], lambda = lambda, rho = 1, epsilon = epsilon,
                 tol = 1e-7, max_iter = max_iter, init = x0)
      } else {
        nonconvexgt(S, penalty = rule, lambda = lambda, epsilon = epsilon, max_iter = max_iter, X0 = x0)
      }
      list(fit = f, iter = attr(f, "iter"), conv = attr(f, "converged"))
    })
    nm <- names(st)
    pr <- t(combn(nm, 2))
    pairs <- data.frame(rep = r, rule = rule, method = method, start_i = pr[, 1], start_j = pr[, 2],
                        dist = apply(pr, 1, function(v) norm(fits[[v[1]]]$fit - fits[[v[2]]]$fit, "F")))
    status <- data.frame(rep = r, rule = rule, method = method, start = nm,
                         iter = sapply(fits, `[[`, "iter"), converged = sapply(fits, `[[`, "conv"))
    list(pairs = pairs, status = status)
  }

  res <- run_parallel(seq_len(nrow(tasks)), run_task, n_cores)
  list(meta = list(type = type, p = p, n = n, n_rep = n_rep, lambda = lambda,
                   epsilon = epsilon, max_iter = max_iter, seed = seed),
       pairs = do.call(rbind, lapply(res, `[[`, "pairs")),
       status = do.call(rbind, lapply(res, `[[`, "status")))
}

# Figures 1 and 2, Tables 2 and 3, Distance Metrics

grid_convexgt <- function(type, p, n, n_rep = 100, lambda_seq,
                          rules = c("hard", "SCAD"), seed = 42, n_cores = 1,
                          tol = 1e-7, max_iter = 10000,
                          epsilon = 1e-3, start = "default", nearpd = FALSE) {

  rules <- match.arg(rules, names(thresh_rules), several.ok = TRUE)
  set.seed(seed)
  Sigma <- make_sigma(type, p)
  d <- sqrt(diag(Sigma))
  target <- Sigma / outer(d, d)

  S_list <- vector("list", n_rep); dat_list <- vector("list", n_rep)
  for (r in seq_len(n_rep)) {
    dat <- scale(rmvnorm(n, mean = rep(0, p), sigma = Sigma))
    dat_list[[r]] <- dat
    S_list[[r]] <- cov(dat)
  }
  start_list <- lapply(dat_list, start_matrix, start = start)
  rm(dat_list)

  grid <- expand.grid(rep = seq_len(n_rep), rule = rules, lambda = lambda_seq,
                      stringsAsFactors = FALSE)

  run_cell <- function(i) {
    r <- grid$rep[i]; rule <- grid$rule[i]; lam <- grid$lambda[i]
    S <- S_list[[r]]
    fn <- thresh_rules[[rule]]

    thr <- fn(S, lam)
    diag(thr) <- diag(S)
    est <- convexgt(S, thresh = fn, lambda = lam,
                    rho = 1, epsilon = epsilon, tol = tol, max_iter = max_iter,
                    init = start_list[[r]])

    out <- data.frame(
      type = type, p = p, n = n, rep = r, seed = seed, rule = rule, lambda = lam, start = start,
      frob_thr = norm(thr - target, "F"), frob_pd = norm(est - target, "F"),
      spec_thr = norm(thr - target, "2"), spec_pd = norm(est - target, "2"),
      frob_pd_thr = norm(est - thr, "F"),
      thr_infeasible = as.integer(!is_feasible(thr, epsilon))
    )
    if (nearpd) out$frob_nearpd_thr <- nearpd_dist(thr)
    out
  }

  do.call(rbind, run_parallel(seq_len(nrow(grid)), run_cell, n_cores))
}

grid_nonconvexgt <- function(type, p, n, n_rep = 100, lambda_seq,
                             rules = c("SCAD", "hard"), epsilon = 1e-3, seed = 42,
                             n_cores = 1, start = "default") {

  set.seed(seed)
  Sigma <- make_sigma(type, p)
  d <- sqrt(diag(Sigma))
  target <- Sigma / outer(d, d)

  S_list <- vector("list", n_rep); dat_list <- vector("list", n_rep)
  for (r in seq_len(n_rep)) {
    dat_list[[r]] <- scale(rmvnorm(n, mean = rep(0, p), sigma = Sigma))
    S_list[[r]] <- cov(dat_list[[r]])
  }
  start_list <- lapply(dat_list, start_matrix, start = start)
  rm(dat_list)

  grid <- expand.grid(rep = seq_len(n_rep), rule = rules, lambda = lambda_seq,
                      stringsAsFactors = FALSE)

  run_cell <- function(i) {
    S <- S_list[[grid$rep[i]]]
    rule <- grid$rule[i]
    lam <- grid$lambda[i]
    thr <- thresh_rules[[rule]](S, lam); diag(thr) <- diag(S)
    X0 <- if (is.null(start_list[[grid$rep[i]]])) l1_alm(S, lam, epsilon) else start_list[[grid$rep[i]]]
    pd <- nonconvexgt(S, penalty = rule, lambda = lam, epsilon = epsilon, X0 = X0)

    data.frame(
      type = type, p = p, n = n, rep = grid$rep[i], seed = seed, rule = rule, lambda = lam, start = start,
      frob_thr = norm(thr - target, "F"), frob_pd = norm(pd - target, "F"),
      spec_thr = norm(thr - target, "2"), spec_pd = norm(pd - target, "2"),
      frob_pd_thr = norm(pd - thr, "F"),
      thr_infeasible = as.integer(!is_feasible(thr, epsilon))
    )
  }
  do.call(rbind, run_parallel(seq_len(nrow(grid)), run_cell, n_cores))
}

# Table 4, Cross Validation

xval_sim <- function(type = "banded", p, n, n_rep = 100,
                   lambda_grid = 10^(seq(log10(1e-3), log10(1), length.out = 15)),
                   rules = c("hard", "SCAD"), seed = 42, n_cores = 1,
                   tol = 1e-7, max_iter = 10000, epsilon = 1e-3) {

  rules <- match.arg(rules, names(thresh_rules), several.ok = TRUE)
  set.seed(seed)
  Sigma <- make_sigma(type, p)
  d <- sqrt(diag(Sigma))
  target <- Sigma / outer(d, d)
  n2 <- round(n / log(n)); n1 <- n - n2

  run_rep <- function(r) {
    set.seed(seed + r)
    dat <- scale(rmvnorm(n, mean = rep(0, p), sigma = Sigma))
    S <- cov(dat)
    S_tr <- vector("list", 5); S_val <- vector("list", 5)
    for (k in 1:5) {
      J <- sample(n)
      S_tr[[k]] <- cov(dat[J[1:n1], , drop = FALSE])
      S_val[[k]] <- cov(dat[J[(n1 + 1):n], , drop = FALSE])
    }
    rep_res <- vector("list", length(rules))
    for (ri in seq_along(rules)) {
      rule <- rules[ri]; fn <- thresh_rules[[rule]]
      xval_err <- numeric(length(lambda_grid))
      for (li in seq_along(lambda_grid)) {
        err <- numeric(5)
        for (k in 1:5) {
          g <- fn(S_tr[[k]], lambda_grid[li]); diag(g) <- diag(S_tr[[k]])
          err[k] <- norm(g - S_val[[k]], "F")
        }
        xval_err[li] <- sum(err)
      }
      lam <- lambda_grid[which.min(xval_err)]
      thr_fit <- fn(S, lam); diag(thr_fit) <- diag(S)
      pd_fit <- convexgt(S, thresh = fn, lambda = lam, rho = 1, epsilon = epsilon,
                         tol = tol, max_iter = max_iter)
      rep_res[[ri]] <- data.frame(
        type = type, p = p, n = n, rep = r, seed = seed, rule = rule, lambda_xval = lam,
        frob_thr = norm(thr_fit - target, "F"), frob_pd = norm(pd_fit - target, "F"),
        spec_thr = norm(thr_fit - target, "2"), spec_pd = norm(pd_fit - target, "2"),
        frob_pd_thr = norm(pd_fit - thr_fit, "F"),
        thr_infeasible = as.integer(!is_feasible(thr_fit, epsilon))
      )
    }
    do.call(rbind, rep_res)
  }

  df <- do.call(rbind, run_parallel(seq_len(n_rep), run_rep, n_cores))
  agg <- aggregate(df[, c("frob_thr", "frob_pd", "spec_thr", "spec_pd", "frob_pd_thr", "lambda_xval", "thr_infeasible")],
                   by = df[, c("type", "p", "n", "rule")], FUN = mean)
  names(agg)[names(agg) == "thr_infeasible"] <- "prop_thr_infeasible"
  agg$n_rep <- n_rep

  list(meta = list(type = type, p = p, n = n, n_rep = n_rep, seed = seed, n_cores = n_cores,
                   rules = sort(unique(df$rule)), lambda_grid = lambda_grid),
       results = agg, reps = df)
}

