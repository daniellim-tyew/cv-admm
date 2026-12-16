starts <- c("Sample", "Rank", "Huber", "Median", "L1ALM", "Identity")
lab <- c(Sample = "Sample", Rank = "Rank", Huber = "Huber", Median = "Median", L1ALM = "$\\ell_1$-ALM", Identity = "Identity")
types <- c(banded = "Banded", ar1 = "AR(1)", block = "Block")
rules <- c(hard = "Hard", SCAD = "SCAD")

panel <- function(x, ru) {
  st <- x$status[x$status$rule == ru & x$status$method == "ConvexGT+", ]
  inf <- unique(st$rep[st$iter > 0])
  pr <- x$pairs[x$pairs$rule == ru & x$pairs$rep %in% inf, ]
  m <- matrix(NA, 6, 6, dimnames = list(starts, starts))
  for (meth in c("ConvexGT+", "NonconvexGT+")) {
    a <- aggregate(dist ~ start_i + start_j, data = pr[pr$method == meth, ], FUN = mean)
    for (k in seq_len(nrow(a))) {
      i <- match(a$start_i[k], starts); j <- match(a$start_j[k], starts)
      lo <- max(i, j); hi <- min(i, j)
      if (meth == "NonconvexGT+") m[lo, hi] <- a$dist[k] else m[hi, lo] <- a$dist[k]
    }
  }
  list(m = m, n_inf = length(inf))
}

panel_tex <- function(title, m) {
  rows <- sapply(starts, function(s) {
    v <- ifelse(is.na(m[s, ]), "", sprintf("%.3f", m[s, ]))
    paste0("\t\t", lab[[s]], " & ", paste(v, collapse = " & "), " \\\\")
  })
  c("\t\\begin{minipage}[t]{0.48\\textwidth}", "\t\\centering", sprintf("\t\\textbf{%s}\\\\[1pt]", title),
    "\t\\begin{tabular}{@{} l cccccc @{}}", "\t\t\\toprule",
    paste0("\t\t & ", paste(lab, collapse = " & "), " \\\\"), "\t\t\\midrule", rows,
    "\t\t\\bottomrule", "\t\\end{tabular}", "\\end{minipage}")
}

out <- c("\\begin{table}[H]", "\t\\centering", "\t\\footnotesize", "\t\\renewcommand{\\arraystretch}{0.8}",
         "\t\\setlength{\\tabcolsep}{1.5pt}", "\t\\setlength{\\aboverulesep}{0.2ex}", "\t\\setlength{\\belowrulesep}{0.3ex}",
         "\t\\makeatletter\\long\\def\\@makecaption#1#2{\\vskip\\abovecaptionskip\\sbox\\@tempboxa{\\footnotesize #1: #2}\\ifdim\\wd\\@tempboxa>\\hsize{\\footnotesize #1: #2}\\par\\else\\global\\@minipagefalse\\hb@xt@\\hsize{\\hfil\\box\\@tempboxa\\hfil}\\fi\\vskip\\belowcaptionskip}\\makeatother",
         "\t\\caption{Average distance $\\|\\wh{\\bSigma}_{(i)} - \\wh{\\bSigma}_{(j)}\\|_F$ between solutions from starting matrices $i$ and $j$ over infeasible replications, $p = 400$, $n = 100$, $\\lambda = 0.1$. Below the diagonal \\ncvgt, above the diagonal \\cgt.}",
         "\t\\label{tab:init_pairwise}", "")
summ <- list()
for (t in names(types)) {
  x <- readRDS(sprintf("results/init_%s.rds", t))
  pans <- lapply(names(rules), function(ru) panel(x, ru)); names(pans) <- names(rules)
  out <- c(out, "\t\\noindent", panel_tex(sprintf("%s, Hard", types[[t]]), pans$hard$m), "\t\\hfill",
           panel_tex(sprintf("%s, SCAD", types[[t]]), pans$SCAD$m), "", "\t\\smallskip", "")
  for (ru in names(rules)) summ[[length(summ) + 1]] <- data.frame(structure = types[[t]], rule = rules[[ru]],
    n_infeasible = pans[[ru]]$n_inf, convexgt_max = max(pans[[ru]]$m[upper.tri(pans[[ru]]$m)]),
    nonconvexgt_min = min(pans[[ru]]$m[lower.tri(pans[[ru]]$m)]), nonconvexgt_max = max(pans[[ru]]$m[lower.tri(pans[[ru]]$m)]),
    nonconvexgt_mean = mean(pans[[ru]]$m[lower.tri(pans[[ru]]$m)]))
}
out <- c(out[seq_len(length(out) - 3)], "\\end{table}")

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
writeLines(out, "output/tables/init_table.tex")
print(do.call(rbind, summ), row.names = FALSE, digits = 3)
