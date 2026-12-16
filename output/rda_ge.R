library(BDgraph)
library(ggplot2)
library(patchwork)
library(scales)
source("R/thresholding.R"); source("R/convexgt.R"); source("R/nonconvexgt.R")

data(geneExpression)
X <- scale(geneExpression)
n <- nrow(X); p <- ncol(X)
S <- cov(X)
eps <- 1e-3
lambda_grid <- 10^(seq(log10(1e-3), log10(1), length.out = 15))

set.seed(42)
n2 <- round(n / log(n)); n1 <- n - n2
folds <- lapply(1:5, function(k) {
  J <- sample(n)
  list(tr = cov(X[J[1:n1], , drop = FALSE]), val = cov(X[J[(n1 + 1):n], , drop = FALSE]))
})
xval_lambda <- function(fn) {
  err <- sapply(lambda_grid, function(l) sum(sapply(folds, function(f) {
    g <- fn(f$tr, l); diag(g) <- diag(f$tr); norm(g - f$val, "F")
  })))
  lambda_grid[which.min(err)]
}

rules <- c(Hard = "hard", SCAD = "SCAD")
fits <- list()
for (r in names(rules)) {
  fn <- thresh_rules[[rules[[r]]]]
  lam <- xval_lambda(fn)
  thr <- fn(S, lam); diag(thr) <- diag(S)
  cv <- convexgt(S, thresh = fn, lambda = lam, rho = 1, epsilon = eps, tol = 1e-7, max_iter = 10000)
  nc <- nonconvexgt(S, penalty = rules[[r]], lambda = lam, epsilon = eps, X0 = l1_alm(S, lam, eps))
  fits[[r]] <- list(lambda = lam, thr = thr, cv = cv, nc = nc)
  ev <- function(A) min(eigen(A, symmetric = TRUE, only.values = TRUE)$values)
  cat(sprintf("%-4s lambda %.4f | min eigenvalue thresholded %.3f, ConvexGT+ %.4f, NonconvexGT+ %.4f | distance from thresholded ConvexGT+ %.2f, NonconvexGT+ %.2f | iterations ConvexGT+ %d, NonconvexGT+ %d\n",
              r, lam, ev(thr), ev(cv), ev(nc), norm(cv - thr, "F"), norm(nc - thr, "F"), attr(cv, "iter"), attr(nc, "iter")))
}
dir.create("results", showWarnings = FALSE)
saveRDS(list(S = S, fits = fits, lambda_grid = lambda_grid, seed = 42), "results/rda_ge_fits.rds")

ord <- hclust(as.dist(1 - abs(S)))$order
mats <- list("Sample covariance" = S,
             "Thresholded hard" = fits$Hard$thr, "ConvexGT+ hard" = fits$Hard$cv, "NonconvexGT+ hard" = fits$Hard$nc,
             "Thresholded SCAD" = fits$SCAD$thr, "ConvexGT+ SCAD" = fits$SCAD$cv, "NonconvexGT+ SCAD" = fits$SCAD$nc)
lab_of <- function(nm) {
  m <- if (startsWith(nm, "NonconvexGT+")) "NonconvexGT+" else if (startsWith(nm, "ConvexGT+")) "ConvexGT+" else return(nm)
  sprintf("<span style='font-family:mono'>%s</span>%s", m, substring(nm, nchar(m) + 1))
}
heat <- function(nm) {
  d <- as.data.frame(as.table(mats[[nm]][ord, ord])); names(d) <- c("row", "col", "value")
  d$row <- as.integer(d$row); d$col <- as.integer(d$col)
  ggplot(d, aes(col, -row, fill = value)) + geom_raster() + coord_fixed() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-1, 1), oob = squish, name = NULL) +
    labs(title = lab_of(nm)) + theme_void(base_size = 9, base_family = "serif") +
    theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = 9),
          panel.border = element_rect(fill = NA, color = "grey40"))
}

eg <- do.call(rbind, lapply(names(mats), function(nm) {
  v <- sort(eigen(mats[[nm]], symmetric = TRUE, only.values = TRUE)$values)
  data.frame(matrix = nm, k = seq_along(v), value = v)
}))
eg$matrix <- factor(eg$matrix, levels = names(mats))
eig <- ggplot(eg[eg$k <= 30, ], aes(k, value, color = matrix, linetype = matrix)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) + geom_line(linewidth = 0.5) +
  scale_color_manual(values = c("grey35", "#eb6834", "#2a78d6", "#4a3aa7", "#eb6834", "#2a78d6", "#4a3aa7"),
                     labels = sapply(names(mats), lab_of)) +
  scale_linetype_manual(values = c("dotted", "solid", "solid", "solid", "22", "22", "22"),
                        labels = sapply(names(mats), lab_of)) +
  labs(title = "Smallest 30 eigenvalues", x = NULL, y = NULL, color = NULL, linetype = NULL) +
  theme_bw(base_size = 8, base_family = "serif") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE, theme = theme(legend.text = ggtext::element_markdown(size = 10))),
         linetype = guide_legend(nrow = 2, byrow = TRUE, theme = theme(legend.text = ggtext::element_markdown(size = 10)))) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 9), legend.key.width = unit(2.4, "lines"),
        legend.text = element_text(size = 10), panel.grid.minor = element_blank())

g <- (heat("Sample covariance") | heat("Thresholded hard") | heat("ConvexGT+ hard") | heat("NonconvexGT+ hard")) /
     (eig | heat("Thresholded SCAD") | heat("ConvexGT+ SCAD") | heat("NonconvexGT+ SCAD")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 10))
g <- g & guides(fill = guide_colorbar(barwidth = unit(12, "lines"), barheight = unit(0.8, "lines")))

dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("output/figures/rda_ge_heatmaps.jpg", g, width = 11, height = 7, dpi = 300)
