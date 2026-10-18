# cv_admm

Code to reproduce the results in *A Convex Optimization Approach to Positive-Definite Covariance Estimation under Nonconvex Thresholding*.

CV-ADMM corrects a generalized-thresholding covariance estimator to be positive definite by solving a convex problem anchored to the thresholded reference matrix. It is compared against NCV-ADM, the nonconvex alternating direction method of Wen et al. (2016).

## Repository layout

```
R/         thresholding.R   thresholding rules (soft, hard, SCAD, Lq)
           cv_admm.R        CV-ADMM
           ncv_adm.R        NCV-ADM and its l1-ALM warm start
           sim_setup.R      covariance models, starting matrices, simulation functions
sims/      sim_init.R       Table 2 (initialization invariance)
           sim_fig1_fig2.R  Figures 1 and 2 (lambda grid)
           sim_xval.R       Table 3 (cross-validation)
output/    init_table.R, xval_table.R, fig1.R, fig2.R, truth_heatmaps.R, rda_ge.R
results/   saved simulation results (.rds) used by the output scripts
```

## Requirements

R (developed with 4.5.1; simulations run with 4.5.2) and the packages

```r
install.packages(c("mvtnorm", "Matrix", "ggplot2", "patchwork", "scales", "BDgraph"))
```

Package versions used to produce the tables and figures: mvtnorm 1.3.3, Matrix 1.7.3, ggplot2 4.0.3, patchwork 1.3.2, scales 1.4.0, BDgraph 2.74.

## Reproducing the tables and figures

Run every script from the repository root. The saved results in `results/` regenerate every table and figure in a few minutes.

```bash
Rscript output/init_table.R      # Table 2   -> output/tables/init_table.tex
Rscript output/fig1.R            # Figure 1  -> output/figures/fig1.png
Rscript output/fig2.R            # Figure 2  -> output/figures/fig2.png
Rscript output/xval_table.R      # Table 3   -> output/tables/xval_table.tex
Rscript output/truth_heatmaps.R  # true covariance models -> output/figures/heatmap_*.png
Rscript output/rda_ge.R          # gene expression data -> output/figures/rda_ge_heatmaps.png
```

The generated `.tex` tables use the manuscript's LaTeX macros (`\wh`, `\bSigma`, `\cvadmm`, `\ncvadm`) and are meant to be included in the manuscript.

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

The initialization and Figure 1 and 2 simulations draw all data up front from a single seed, so their results do not depend on the number of cores. Small floating-point differences can arise across CPUs and linear algebra libraries.

## NCV-ADM implementation

`R/ncv_adm.R` is an R translation of the MATLAB code released by Wen et al. (2016), "Positive definite estimation of large covariance matrix using generalized nonconvex penalties," available at https://github.com/FWen/Nonconvex-PDLCE. The translation follows their code line by line, including the penalty parameter schedule (rho starting at 1 and multiplied by 1.085 each iteration), the proximal weights (ck = dk = 0.1), the stopping rule, the iteration limits, and the l1-ALM warm start. Two differences from their code:

- Loops over matrix columns are vectorized in R, which gives identical results.
- Their simulation driver computes the sample covariance of the raw data, while here the data are standardized first, for both NCV-ADM and CV-ADMM, so both methods are compared on the same input.

Any errors in the translation are ours.
