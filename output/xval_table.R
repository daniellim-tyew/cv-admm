models <- c(Banded = "banded", "AR(1)" = "ar1", Block = "block")
rules <- c(hard = "Hard", SCAD = "SCAD")
p_vals <- c(100, 400); n_vals <- c(100, 200, 400, 800)

res <- lapply(models, function(t) do.call(rbind, lapply(readRDS(sprintf("results/xval_%s.rds", t)), `[[`, "results")))

bold_min <- function(x, other) {
  s <- sprintf("%.2f", x)
  if (round(x, 2) < round(other, 2)) sprintf("\\textbf{%s}", s) else s
}

out <- c(
  "\\begin{table}[H]",
  "  \\centering",
  "  \\footnotesize",
  "  \\renewcommand{\\arraystretch}{0.8}",
  "  \\setlength{\\tabcolsep}{3pt}",
  "  \\definecolor{thrcol}{RGB}{198,219,239}",
  "  \\definecolor{pdcol}{RGB}{245,235,215}",
  "  \\makeatletter\\long\\def\\@makecaption#1#2{\\vskip\\abovecaptionskip\\sbox\\@tempboxa{\\footnotesize #1: #2}\\ifdim\\wd\\@tempboxa>\\hsize{\\footnotesize #1: #2}\\par\\else\\global\\@minipagefalse\\hb@xt@\\hsize{\\hfil\\box\\@tempboxa\\hfil}\\fi\\vskip\\belowcaptionskip}\\makeatother",
  "  \\caption{Average Frobenius (operator) norm loss to $\\bSigma$ over 100 replications at the cross-validated $\\lambda$. Bold indicates the smaller loss of the two estimators under each norm.}",
  "  \\label{tab:xval}",
  "  \\vspace{4mm}",
  sprintf("  \\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}} l l %s @{}}",
          paste(rep(">{\\footnotesize}c >{\\footnotesize}c", length(models)), collapse = " ")),
  "    \\hline",
  sprintf("     & & %s \\\\", paste(sprintf("\\multicolumn{2}{c}{%s}", names(models)), collapse = " & ")),
  paste0("    ", paste(sprintf("\\cline{%d-%d}", 3 + 2 * (seq_along(models) - 1), 4 + 2 * (seq_along(models) - 1)), collapse = "")),
  sprintf("    $p$, $n$ & Rule & %s \\\\",
          paste(rep("$\\wh{\\bSigma}^{\\mathrm{GT}}_{\\lambda}$ & \\cvadmm", length(models)), collapse = " & ")),
  "    \\hline"
)

row_idx <- 0
for (p in p_vals) {
  for (n in n_vals) {
    first <- TRUE
    for (ru in names(rules)) {
      row_idx <- row_idx + 1
      shade <- if (row_idx %% 2 == 1) 35 else 15
      pn_col <- if (first) sprintf("\\multirow{%d}{*}{$%d,%d$}", length(rules), p, n) else ""
      cells <- unlist(lapply(res, function(r) {
        row <- r[r$p == p & r$n == n & r$rule == ru, ]
        if (nrow(row) == 0) return(c("--", "--"))
        c(sprintf("\\cellcolor{thrcol!%d}%s (%s)", shade, bold_min(row$frob_thr, row$frob_pd), bold_min(row$spec_thr, row$spec_pd)),
          sprintf("\\cellcolor{pdcol!%d}%s (%s)", shade, bold_min(row$frob_pd, row$frob_thr), bold_min(row$spec_pd, row$spec_thr)))
      }))
      out <- c(out, sprintf("    %s & %s & %s \\\\", pn_col, rules[[ru]], paste(cells, collapse = " & ")))
      first <- FALSE
    }
    out <- c(out, "    \\hline")
  }
}
out <- c(out, "  \\end{tabular*}", "\\end{table}")

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
writeLines(out, "output/tables/xval_table.tex")

pct <- do.call(rbind, lapply(names(res), function(m) { d <- res[[m]]; d$model <- m; d }))
pct$pct <- 100 * (pct$frob_thr - pct$frob_pd) / pct$frob_thr
pct <- pct[order(pct$model, pct$rule, pct$p, pct$n), c("model", "rule", "p", "n", "frob_thr", "frob_pd", "pct", "lambda_xval")]
print(pct, row.names = FALSE, digits = 3)
