# Helper functions

to_corr <- function(S) {
  std <- sqrt(diag(S))
  list(S = diag(1 / std) %*% S %*% diag(1 / std), std = std)
}
from_corr <- function(X, std) diag(std) %*% X %*% diag(std)

# l1-ALM Warm Start

l1_alm <- function(S, lambda, epsilon, X0 = NULL, max_iter = 200, tol = 1e-7) {
  n <- nrow(S)
  cs <- to_corr(S); S <- cs$S
  X <- if (is.null(X0)) matrix(0, n, n) else to_corr(X0)$S
  rho <- 1
  W <- matrix(0, n, n)
  lt <- lower.tri(S)

  for (iter in 1:max_iter) {
    Xm1 <- X
    A <- X - W / rho
    V <- matrix(0, n, n)
    V[lt] <- lq_thresh(A[lt], 1, lambda, rho)
    V <- V + t(V)
    diag(V) <- 1

    X <- 1 / (1 + rho) * (S + rho * V + W)
    eg <- eigen(X, symmetric = TRUE)
    val <- eg$values; val[val < epsilon] <- epsilon
    X <- eg$vectors %*% diag(val) %*% t(eg$vectors)
    X <- (X + t(X)) / 2

    W <- W - rho * (X - V)

    if (rho * norm(X - Xm1, "F") < n * tol && norm(X - V, "F") < n * tol) break
  }
  from_corr(X, cs$std)
}

# NonconvexGT+ Algorithm

nonconvexgt <- function(S, penalty = c("SCAD", "hard"), lambda, epsilon,
                        X0 = NULL, max_iter = 400, tol = 1e-7, scad_a = 3.7) {
  penalty <- match.arg(penalty)
  n <- nrow(S)
  cs <- to_corr(S); S <- cs$S
  X <- if (is.null(X0)) matrix(0, n, n) else to_corr(X0)$S
  rho <- 1
  V1 <- matrix(0, n, n); V2 <- matrix(0, n, n)
  ck <- 0.1; dk <- 0.1
  lt <- lower.tri(S)
  converged <- FALSE

  for (iter in 1:max_iter) {
    Xm1 <- X
    rho <- rho * 1.085

    Z1 <- (rho * X + ck * V1) / (rho + ck)
    V1 <- matrix(0, n, n)
    V1[lt] <- if (penalty == "SCAD") {
      SCAD_thresh(Z1[lt], lambda / (rho + ck), a_scad = scad_a)
    } else {
      lq_thresh(Z1[lt], 0, lambda, rho + ck)
    }
    V1 <- V1 + t(V1)
    diag(V1) <- 1

    Z2 <- (rho * X + dk * V2) / (rho + dk)
    eg <- eigen(Z2, symmetric = TRUE)
    val <- eg$values; val[val < epsilon] <- epsilon
    V2 <- eg$vectors %*% diag(val) %*% t(eg$vectors)

    X <- 1 / (1 + 2 * rho) * (S + rho * (V1 + V2))
    X <- (X + t(X)) / 2

    if (norm(X - Xm1, "F") < n * tol) { converged <- TRUE; break }
  }
  out <- from_corr(X, cs$std)
  attr(out, "iter") <- iter
  attr(out, "converged") <- converged
  out
}
