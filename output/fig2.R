library(ggplot2)

rows <- list()
for (t in c("banded", "ar1", "block")) {
  x <- readRDS(sprintf("results/fig1_fig2_%s.rds", t))
  for (r in x$runs) {
    d <- r$reps
    d <- d[d$thr_infeasible == 1, ]
    d$rule <- ifelse(d$rule == "hard", "Hard", "SCAD")
    rows[[length(rows) + 1]] <- data.frame(structure = t, rule = d$rule, lambda = d$lambda,
                                           method = r$method, start = r$start, delta = d$frob_thr - d$frob_pd)
  }
}
agg <- aggregate(delta ~ structure + rule + lambda + method + start, data = do.call(rbind, rows), FUN = mean)
agg$structure <- factor(agg$structure, levels = c("banded", "ar1", "block"), labels = c("Banded", "AR(1)", "Block"))

agg <- agg[!(agg$method == "ConvexGT+" & agg$start != "default"), ]
start_lab <- c(default = "\u2113\u2081-ALM", sample = "sample", rank = "rank", huber = "Huber", median = "median", identity = "identity")
agg$series <- with(agg, ifelse(method == "ConvexGT+", "ConvexGT+, any start", paste0("NonconvexGT+, ", start_lab[start])))
lev <- c("ConvexGT+, any start", paste0("NonconvexGT+, ", start_lab))
agg$series <- factor(agg$series, levels = lev)
agg$grp <- paste(agg$method, agg$start)
agg <- agg[order(agg$series == "ConvexGT+, any start"), ]

cols <- c("#2a78d6", "#eb6834", "#199e70", "#c98500", "#d55181", "#008300", "#4a3aa7")
lt <- c("solid", "solid", "44", "dotdash", "longdash", "twodash", "11")
lw <- c(0.85, 0.6, 0.5, 0.5, 0.5, 0.5, 0.6)
names(cols) <- names(lt) <- names(lw) <- lev
tt <- function(m, rest) sprintf("<span style='font-family:mono'>%s</span>%s", m, rest)
labs_expr <- c(tt("ConvexGT+", ", any start"), tt("NonconvexGT+", paste0(", ", start_lab)))
names(labs_expr) <- lev
# ConvexGT+ last, matching Table 3
ord <- c(lev[2:7], lev[1])

g <- ggplot(agg, aes(lambda, delta, group = grp, color = series, linetype = series, linewidth = series)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_line() + facet_grid(rule ~ structure, scales = "free") +
  scale_color_manual(values = cols, breaks = ord, labels = labs_expr[ord]) + scale_linetype_manual(values = lt, breaks = ord, labels = labs_expr[ord]) +
  scale_linewidth_manual(values = lw, breaks = ord, labels = labs_expr[ord]) +
  guides(color = guide_legend(ncol = 1)) +
  labs(x = expression(lambda), y = expression(bar(delta)[lambda]), color = NULL, linetype = NULL, linewidth = NULL) +
  theme_bw(base_size = 8, base_family = "serif") +
  theme(legend.position = "right", legend.key.width = unit(2.2, "lines"), legend.margin = margin(0, 0, 0, 0),
        legend.text = ggtext::element_markdown(),
        strip.background = element_rect(fill = "grey93", color = "grey30", linewidth = 0.3),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
        panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.4))

dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("output/figures/fig2.jpg", g, width = 6.5, height = 3.3, dpi = 300)
