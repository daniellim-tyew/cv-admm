models <- c(banded = "Banded", ar1 = "AR(1)", block = "Block")
rules <- c(hard = "Hard", SCAD = "SCAD")
starts <- c(rank = "$\\wh{\\bSigma}^{(0)}_1$ (rank-based)", huber = "$\\wh{\\bSigma}^{(0)}_2$ (Huber-type)",
            median = "$\\wh{\\bSigma}^{(0)}_3$ (median-of-means)", sample = "$\\wh{\\bSigma}^{(0)}_4$ (sample)",
            identity = "$\\wh{\\bSigma}^{(0)}_5$ (identity)", default = "$\\wh{\\bSigma}^{(0)}_6$ ($\\ell_1$-ALM)")

rows <- list()
for (t in names(models)) {
  x <- readRDS(sprintf("results/fig1_fig2_%s.rds", t))
  for (r in x$runs) {
    d <- r$reps
    d <- d[d$thr_infeasible == 1, ]
    rows[[length(rows) + 1]] <- data.frame(structure = t, rule = d$rule, lambda = d$lambda,
                                           method = r$method, start = r$start, step = d$frob_pd_thr)
    if (r$method == "ConvexGT+" && r$start == "default")
      rows[[length(rows) + 1]] <- data.frame(structure = t, rule = d$rule, lambda = d$lambda,
                                             method = "nearPD", start = "nearPD", step = d$frob_nearpd_thr)
  }
}
curves <- aggregate(step ~ structure + rule + lambda + method + start, data = do.call(rbind, rows), FUN = mean)
avg <- aggregate(step ~ structure + rule + method + start, data = curves, FUN = mean)

row_tex <- function(label, method, start, bold = FALSE) {
  fmt <- if (bold) "\\textbf{%.2f}" else "%.2f"
  if (bold) label <- sprintf("\\textbf{%s}", label)
  cells <- unlist(lapply(names(rules), function(ru) sapply(names(models), function(t)
    sprintf(fmt, avg$step[avg$structure == t & avg$rule == ru & avg$method == method & avg$start == start]))))
  sprintf("    %s & %s \\\\", label, paste(cells, collapse = " & "))
}

out <- c(
  "\\begin{table}[H]",
  "  \\centering",
  "  \\footnotesize",
  "  \\makeatletter\\long\\def\\@makecaption#1#2{\\vskip\\abovecaptionskip\\sbox\\@tempboxa{\\footnotesize #1: #2}\\ifdim\\wd\\@tempboxa>\\hsize{\\footnotesize #1: #2}\\par\\else\\global\\@minipagefalse\\hb@xt@\\hsize{\\hfil\\box\\@tempboxa\\hfil}\\fi\\vskip\\belowcaptionskip}\\makeatother",
  "  \\caption{Average $\\|\\wh{\\bSigma}^{\\mathrm{GT}+}_{\\lambda} - \\wh{\\bSigma}^{\\mathrm{GT}}_{\\lambda}\\|_F$ over the $\\lambda$ grid from Figure~\\ref{fig:raw_to_pd_distance}, $p = 400$, $n = 100$. Bold indicates the smallest average distance among the two methods.}",
  "  \\label{tab:dev_summary}",
  "  \\vspace{2mm}",
  "  \\setlength{\\tabcolsep}{1pt}",
  "  \\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}} l cccccc @{}}",
  "    \\hline",
  sprintf("     & %s \\\\", paste(sprintf("\\multicolumn{3}{c}{%s}", rules), collapse = " & ")),
  "    \\cline{2-4}\\cline{5-7}",
  sprintf("     & %s & %s \\\\", paste(models, collapse = " & "), paste(models, collapse = " & ")),
  "    \\hline",
  unlist(lapply(names(starts), function(s) row_tex(paste0("\\ncvgt, ", starts[[s]]), "NonconvexGT+", s))),
  row_tex("\\cgt, any start", "ConvexGT+", "default", bold = TRUE),
  row_tex("\\texttt{nearPD} bound", "nearPD", "nearPD"),
  "    \\hline",
  "  \\end{tabular*}",
  "\\end{table}"
)

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
writeLines(out, "output/tables/table2.tex")
