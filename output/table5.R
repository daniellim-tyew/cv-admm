x <- readRDS("results/rda_ge_fits.rds")
tol <- 0.01

off <- function(A) A[upper.tri(A)]
min_eig <- function(A) min(eigen(A, symmetric = TRUE, only.values = TRUE)$values)
stats <- function(A, thr) c(eig = min_eig(A), dist = norm(A - thr, "F"), entries = sum(abs(off(A)) > tol))
bold_min <- function(x, other, fmt) {
  s <- sprintf(fmt, x)
  if (x < other) sprintf("\\textbf{%s}", s) else s
}

eig <- dist <- entries <- c()
for (r in names(x$fits)) {
  f <- x$fits[[r]]
  th <- stats(f$thr, f$thr); cv <- stats(f$cv, f$thr); nc <- stats(f$nc, f$thr)
  eig <- c(eig, sprintf("$%.3f$", c(th[["eig"]], cv[["eig"]], nc[["eig"]])))
  dist <- c(dist, "--", bold_min(cv[["dist"]], nc[["dist"]], "%.2f"), bold_min(nc[["dist"]], cv[["dist"]], "%.2f"))
  entries <- c(entries, sprintf("%d", c(th[["entries"]], cv[["entries"]], nc[["entries"]])))
}
ests <- rep(c("$\\wh{\\bSigma}_{\\lambda}$", "$\\wh{\\bSigma}^{\\cvadmm}_{\\lambda}$", "$\\wh{\\bSigma}^{\\ncvadm}_{\\lambda}$"), times = 2)

out <- c(
  "\\begin{table}[H]",
  "  \\centering",
  "  \\footnotesize",
  "  \\makeatletter\\long\\def\\@makecaption#1#2{\\vskip\\abovecaptionskip\\sbox\\@tempboxa{\\footnotesize #1: #2}\\ifdim\\wd\\@tempboxa>\\hsize{\\footnotesize #1: #2}\\par\\else\\global\\@minipagefalse\\hb@xt@\\hsize{\\hfil\\box\\@tempboxa\\hfil}\\fi\\vskip\\belowcaptionskip}\\makeatother",
  sprintf("  \\caption{Estimates for the \\texttt{geneExpression} data at the cross-validated $\\lambda$, with entries counted among the 4950 off-diagonal pairs when their magnitude exceeds %.2f, $p = 100$, $n = 60$.}", tol),
  "  \\label{tab:rda}",
  "  \\vspace{4mm}",
  "  \\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}} l cccccc @{}}",
  "    \\hline",
  sprintf("     & %s \\\\", paste(sprintf("\\multicolumn{3}{c}{%s}", names(x$fits)), collapse = " & ")),
  "    \\cline{2-4}\\cline{5-7}",
  sprintf("     & %s \\\\", paste(ests, collapse = " & ")),
  "    \\hline",
  sprintf("    Smallest eigenvalue & %s \\\\", paste(eig, collapse = " & ")),
  sprintf("    Distance from $\\wh{\\bSigma}_{\\lambda}$ & %s \\\\", paste(dist, collapse = " & ")),
  sprintf("    Entries & %s \\\\", paste(entries, collapse = " & ")),
  "    \\hline",
  "  \\end{tabular*}",
  "\\end{table}"
)

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
writeLines(out, "output/tables/table5.tex")
