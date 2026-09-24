# volcanoPower

An R package that adds per-gene statistical power to DESeq2 results and visualizes them as a power-aware volcano plot. Being developed for publication as a Bioinformatics Application Note.

## Core idea

DESeq2 reports `lfcSE` (standard error of the log2 fold change) for every gene. This already encodes sample size, gene-specific dispersion, and expression level. We use it to calculate per-gene power to detect a pre-specified biologically meaningful effect size:

```
ncp   = target_lfc / lfcSE
power = pnorm(ncp - 1.96) + pnorm(-ncp - 1.96)
```

Genes are then classified as "well-powered" or "underpowered" and colored accordingly on the volcano plot. This replaces the arbitrary |log2FC| > 1 threshold with a principled, gene-specific criterion.

## Package structure

```
R/
  add_power.R        # core calculation; returns data frame with power, is_powered, category
  power_volcano.R    # ggplot2 volcano plot; supports ggrepel labels
  power_summary.R    # console summary table
DESCRIPTION
NAMESPACE
LICENSE
test_package.R            # end-to-end demo/test; writes figures/test_volcano.pdf
simulation_study.R        # paper figures; output ../simulation_figures/
real_data_validation.R    # Schurch validation; output ../simulation_figures/
methods_comparison.R      # 3-strategy comparison sims; writes results/*_n<G>_fc<F>.csv
scripts/                  # blog figure generators (run from repo root)
  volcano_comparison.R        # traditional vs power-aware, side by side -> figures/
  methods_comparison_figure.R  # TPR + winner's-curse inflation -> figures/
figures/                  # generated figure outputs (committed)
results/                  # methods comparison replicate/summary CSVs (committed)
```

## Exported functions

- `add_power(res, target_lfc = log2(1.5), alpha = 0.05, power_threshold = 0.80)` — takes a `DESeqResults` object or any data frame with `log2FoldChange`, `lfcSE`, `padj`; returns data frame with `power`, `is_powered`, `category` added
- `power_volcano(res, ..., label_top = 0)` — returns a ggplot object; uses `ggrepel` for labels if installed
- `power_summary(res, ...)` — prints breakdown table, returns data frame invisibly

Both `results()` and `lfcShrink()` output are supported.

## R environment

Use the `bioinfoR` mamba environment at `~/miniforge3` (R 4.5.3, DESeq2 1.50.2,
ggplot2 4.0.3, ggrepel 0.9.8, devtools 2.5.2).

```bash
mamba run -n bioinfoR Rscript <script.R>
```

Scripts use relative paths (`devtools::load_all(".")`, output to
`../simulation_figures/`) — run them from the repository root.

## Running the test

```bash
mamba run -n bioinfoR Rscript test_package.R
```

Simulates 5000 genes (n=6 per group, realistic NB dispersions), runs DESeq2, tests all three exported functions, saves `figures/test_volcano.pdf`.

## Simulation study

`simulation_study.R` produces the paper figures. Run with the same conda command above. Takes ~15 minutes on first run; subsequent runs load cached DESeq2 results from `../simulation_figures/cache/`.

Output goes to `../simulation_figures/`:
- `fig1_power_distribution.pdf` — power histograms for n = 3, 6, 10
- `fig2_winners_curse.pdf` — observed vs true log2FC, colored by power (n=3)
- `fig3_recall.pdf` — recall across sample sizes, three filtering strategies
- `figs1_sensitivity.pdf` — sensitivity to target effect size choice

To regenerate figures without re-running DESeq2, the cache RDS files must exist. Delete `../simulation_figures/cache/` to force a full re-run.

## Real-data validation

`real_data_validation.R` validates the power filter using the Schurch et al. 2016
*S. cerevisiae* dataset (ENA: ERP004763; FigShare: doi:10.6084/m9.figshare.1425503).
48 biological replicates of WT vs Δ*snf2*.

Strategy: ground truth from all 96 samples (DESeq2, padj < 0.001 → 3880 DEGs),
then subsample n = 3, 5, 8, 12 per group (50 draws each) and measure recall of
each filter against ground truth.

Key result (mean recall across 50 draws):

| n/group | Sig-only | Power-aware | FC (|lfc|>1) |
|---------|----------|-------------|--------------|
| 3       | 34.7%    | 20.6%       | 12.7%        |
| 5       | 55.0%    | 43.5%       | 13.0%        |
| 8       | 69.5%    | 61.2%       | 13.5%        |
| 12      | 82.0%    | 76.9%       | 13.7%        |

The fold-change filter caps at ~13–14% at all sample sizes because *snf2* (chromatin
remodeling) affects thousands of genes with small effects. Power-aware recall grows
with n and mirrors the simulation pattern.

Output: `../simulation_figures/figs2_real_data_recall.pdf`
Cache: `../simulation_figures/cache/schurch/` (raw TSVs) and
`../simulation_figures/cache/schurch_*.rds` (DESeq2 results).
First run downloads data from FigShare and takes ~10 minutes; subsequent runs are fast.

## Publication plan

Target: **Bioinformatics Application Notes** (Oxford Academic), 2-page limit.

Remaining work:
1. Real dataset validation — two public RNA-seq datasets, same comparison, check replication rates
2. Paper draft — blog post (`../power_aware_volcano_blog.md`) is the intro first draft
3. Package polish — vignette, `.gitignore`, push to GitHub

## Key design decisions

- Power uses **asymptotic normality** of DESeq2's Wald test (not t-distribution) — correct for large-sample NB GLM
- Power is calculated at a **pre-specified target** effect, not the observed effect — avoids winner's curse circularity
- `lfcSE` from `lfcShrink()` (apeglm/ashr) is preferred as it gives better per-gene SE estimates
- The fold-change filter caps recall at ~50% because it permanently excludes small-effect genes regardless of power; the power filter correctly admits these when evidence is adequate
