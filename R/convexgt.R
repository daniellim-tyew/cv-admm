# ConvexGT+ Algorithm

convexgt <- function(S, thresh = soft_thresh, eigen_const = TRUE, lambda, rho = 1,
                     epsilon = 0.001, tol = 1e-7, max_iter = 1000, init = NULL) {

  ref <- thresh(S, lambda)
  diag(ref) <- diag(S)

  if (eigen_const != FALSE && min(eigen(ref, symmetric = TRUE, only.values = TRUE)$values) >= epsilon) {
    attr(ref, "iter") <- 0
    attr(ref, "converged") <- TRUE
    return(ref)
  }

  z_lambda <- if (identical(thresh, hard_thresh)) sqrt(2 * lambda) else lambda

  p <- dim(S)[1]
  Theta <- if (is.null(init)) ref else init
  Z <- if (is.null(init)) matrix(0, p, p) else init - ref
  diag(Z) <- 0
  U <- matrix(0, p, p)
  iter <- 0
  error <- 1

  while (error > tol & iter < max_iter) {

    iter <- iter + 1
    Theta_old <- Theta
    Theta <- 1 / (1 + rho) * S + rho / (1 + rho) * (ref + Z - U)

    if (eigen_const != FALSE) {
      eig <- eigen(Theta, symmetric = TRUE)
      eigvals <- eig$values
      eigvals[eigvals <= epsilon] <- epsilon
      Theta <- eig$vectors %*% diag(eigvals) %*% t(eig$vectors)
    }

    A <- Theta - ref + U
    Z <- soft_thresh(A, z_lambda / rho)
    diag(Z) <- 0
    U <- U + Theta - ref - Z

    error <- mean(abs(Theta - Theta_old))
  }

  attr(Theta, "iter") <- iter
  attr(Theta, "converged") <- error <= tol
  Theta
}
