# ConvexGT+

Code to reproduce the results in *Convex Approximation of the Generalized Thresholding Estimator* by Daniel Lim and Rakheon Kim.

ConvexGT+ makes a generalized-thresholding covariance estimator positive definite by solving a convex problem anchored to the thresholded reference matrix. It is compared against NonconvexGT+, the nonconvex alternating direction method of Wen et al. (2016).

## Repository layout

```
R/         thresholding.R   thresholding rules (soft, hard, SCAD, Lq)
           convexgt.R       ConvexGT+, convexgt()
           nonconvexgt.R    NonconvexGT+, nonconvexgt(), and its l1-ALM warm start l1_alm()
           sim_setup.R      covariance models, starting matrices, simulation functions
sims/      sim_init.R       Table 1 (initialization invariance)
           sim_fig1_fig2.R  Figures 1 and 2, Tables 2 and 3 (lambda grid)
           sim_xval.R       Table 4 (cross-validation)
output/    scripts that build Tables 1 to 5, Figures 1 to 3, and the true covariance heatmaps
results/   saved simulation results (.rds) used by the output scripts
```

## Requirements

R (developed with 4.5.1; simulations run with 4.5.2) and the packages

```r
install.packages(c("mvtnorm", "Matrix", "ggplot2", "patchwork", "scales", "ggtext", "BDgraph"))
```

Package versions used to produce the tables and figures: mvtnorm 1.3.3, Matrix 1.7.3, ggplot2 4.0.3, patchwork 1.3.2, scales 1.4.0, ggtext 0.2.0, BDgraph 2.74.

## Reproducing the tables and figures

Run every script from the repository root. The saved results in `results/` regenerate every table and figure in a few minutes.

```bash
Rscript output/init_table.R      # Table 1   -> output/tables/init_table.tex
Rscript output/fig1.R            # Figure 1  -> output/figures/fig1.jpg
Rscript output/table2.R          # Table 2   -> output/tables/table2.tex
Rscript output/fig2.R            # Figure 2  -> output/figures/fig2.jpg
Rscript output/table3.R          # Table 3   -> output/tables/table3.tex
Rscript output/xval_table.R      # Table 4   -> output/tables/xval_table.tex
Rscript output/rda_ge.R          # Figure 3  -> output/figures/rda_ge_heatmaps.jpg
Rscript output/table5.R          # Table 5   -> output/tables/table5.tex (run after rda_ge.R)
Rscript output/truth_heatmaps.R  # true covariance models -> output/figures/heatmap_*.png
```

The generated `.tex` tables use the manuscript's LaTeX macros (`\wh`, `\bSigma`, `\cgt`, `\ncvgt`) and are meant to be included in the manuscript.

## Rerunning the simulations

Each simulation script takes the covariance model (`banded`, `ar1`, or `block`) and an optional number of cores (default 1, serial).

```bash
Rscript sims/sim_init.R banded 48
Rscript sims/sim_fig1_fig2.R ar1 48
Rscript sims/sim_xval.R block 48
```

They write `results/init_<type>.rds`, `results/fig1_fig2_<type>.rds`, and `results/xval_<type>.rds`.

## Computing environment

The published results were computed on the Kodiak high-performance computing cluster at Baylor University, using one node with 48 cores and R 4.5.2. Each simulation took several hours per covariance model on 48 cores; serial runs take days.

All three simulations are seeded so that their results do not depend on the number of cores. Small floating-point differences can arise across CPUs and linear algebra libraries.

## NonconvexGT+ implementation

`R/nonconvexgt.R` is an R translation of the MATLAB code released by Wen et al. (2016), "Positive definite estimation of large covariance matrix using generalized nonconvex penalties," available at https://github.com/FWen/Nonconvex-PDLCE. The translation follows their code line by line, including the penalty parameter schedule (rho starting at 1 and multiplied by 1.085 each iteration), the proximal weights (ck = dk = 0.1), the stopping rule, and the iteration limits.

Any errors in the translation are ours.
