# Thresholding Functions

soft_thresh <- function(a, lambda) {
  as.matrix(sign(a) * pmax(0, abs(a) - lambda))
}

hard_thresh <- function(a, lambda) {
  thr <- sqrt(2 * lambda)
  as.matrix(a * (pmax(0, abs(a) - thr) != 0))
}

SCAD_thresh <- function(a, lambda, a_scad = 3.7) {
  abs_a <- abs(a)
  result <- ifelse(abs_a <= 2 * lambda,
                   sign(a) * pmax(0, abs_a - lambda),
                   ifelse(abs_a <= a_scad * lambda,
                          ((a_scad - 1) * a - sign(a) * a_scad * lambda) / (a_scad - 2),
                          a))
  as.matrix(result)
}

lq_thresh <- function(b, q, lam, L) {
  if (q == 0) {
    x <- b
    x[abs(b) <= sqrt(2 * lam / L)] <- 0
    return(x)
  }
  if (q == 1) return(sign(b) * pmax(abs(b) - lam / L, 0))

  x <- numeric(length(b))
  beta <- (L / (lam * q * (1 - q)))^(1 / (q - 2))
  f1 <- lam * q * beta^(q - 1) + L * beta - L * abs(b)
  i0 <- which(f1 < 0)
  if (length(i0) > 0) {
    b_u <- abs(b[i0])
    x_u <- b_u
    for (i in 1:10) {
      d <- (lam * q * x_u^(q - 1) + L * x_u - L * b_u) /
           (lam * q * (q - 1) * x_u^(q - 2) + L)
      x_u <- x_u - d
      if (sqrt(sum(d^2)) < sqrt(length(x_u)) * 1e-6) break
    }
    x_u <- x_u * sign(b[i0])
    i1 <- (L / 2 * b_u^2 - lam * abs(x_u)^q - L / 2 * (x_u - b[i0])^2) < 0
    x_u[i1] <- 0
    x[i0] <- x_u
  }
  x
}

thresh_rules <- list(
  hard = hard_thresh,
  SCAD = SCAD_thresh
)
