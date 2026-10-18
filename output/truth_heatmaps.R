source("R/sim_setup.R")

p <- 100
pal <- colorRampPalette(c("#D9D9D9", "#4575B4", "#74ADD1", "#FEE090", "#FDAE61", "#F46D43"))(200)

draw <- function(Sigma, file) {
  off <- Sigma; diag(off) <- NA
  z <- off / max(off, na.rm = TRUE)
  png(file, width = 660, height = 660)
  par(mar = c(0, 0, 0, 0))
  image(t(z[p:1, ]), col = pal, zlim = c(0, 1), axes = FALSE, useRaster = TRUE)
  d <- matrix(NA, p, p); diag(d) <- 1
  image(t(d[p:1, ]), col = "black", add = TRUE, useRaster = TRUE)
  dev.off()
}

dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
for (t in c("banded", "ar1", "block")) draw(make_sigma(t, p), sprintf("output/figures/heatmap_%s.png", t))
