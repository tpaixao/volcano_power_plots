# volcanoPower

An R package that adds per-gene statistical power to DESeq2 results and visualises
them as a power-aware volcano plot.

## Overview

`volcanoPower` replaces arbitrary fold-change thresholds with a principled,
per-gene power criterion: the probability of detecting a pre-specified biologically
meaningful effect size given the precision achieved in the experiment. It uses
DESeq2's per-gene standard error (`lfcSE`), which already encodes sample size,
gene-specific dispersion, and expression level.

```
ncp   = target_lfc / lfcSE
power = pnorm(ncp - 1.96) + pnorm(-ncp - 1.96)
```

Genes are classified as *Significant & well-powered*, *Significant & underpowered*,
or *Not significant* and coloured accordingly on the volcano plot.

## Installation

The package is not yet on CRAN. Install it directly from this repository:

```r
# install.packages("devtools")
devtools::install_github("tpaixao/volcano_power_plots",
                         subdir = "volcanoPower")
```

Or load it in-place during development:

```r
devtools::load_all("path/to/volcanoPower")
```

## Quick start

```r
library(volcanoPower)

# res  — a DESeqResults object (from results() or lfcShrink())
power_summary(res)          # print breakdown table
power_volcano(res)          # return ggplot object
```

`add_power()` is the underlying workhorse:

```r
df <- add_power(res,
                target_lfc      = log2(1.5),  # 1.5-fold target
                alpha           = 0.05,
                power_threshold = 0.80)
# df gains columns: power, is_powered, category
```

Both `results()` and `lfcShrink()` output are supported; `lfcShrink` (apeglm/ashr)
is preferred because posterior standard errors are better calibrated for
low-count genes.

## R environment

The package is developed inside the **`bioinfoR`** conda environment
(`C:\Apps\miniforge3`), which provides DESeq2 1.50.2 and devtools.

Run any R script in that environment with:

```powershell
& "C:\Apps\miniforge3\Scripts\conda.exe" run -n bioinfoR Rscript <script.R>
```

## Building the vignette

The vignette is a Sweave/knitr document (`vignettes/volcanoPower.Rnw`) that
produces `vignettes/volcanoPower.pdf`.

### Option 1 — via devtools (recommended)

```powershell
& "C:\Apps\miniforge3\Scripts\conda.exe" run -n bioinfoR Rscript -e "devtools::build_vignettes('.')"
```

The compiled PDF is placed in `inst/doc/volcanoPower.pdf` and a copy remains in
`vignettes/volcanoPower.pdf`.

### Option 2 — manually with knitr + pdflatex

```powershell
# 1. Weave the Rnw -> TeX
& "C:\Apps\miniforge3\Scripts\conda.exe" run -n bioinfoR Rscript -e "knitr::knit('vignettes/volcanoPower.Rnw', output = 'vignettes/volcanoPower.tex')"

# 2. Compile TeX -> PDF (run twice for cross-references)
pdflatex -output-directory vignettes vignettes/volcanoPower.tex
pdflatex -output-directory vignettes vignettes/volcanoPower.tex
```

### Forcing a clean rebuild

knitr caches intermediate results in `vignettes/cache/`. If the output looks
stale after editing the Rnw source, delete the cache first:

```powershell
Remove-Item -Recurse -Force vignettes\cache
Remove-Item -Force vignettes\volcanoPower.tex   # optional
```

Then rebuild with either option above.

## Running the test suite

Simulates 5,000 genes (n = 6 per group, realistic NB dispersions), runs DESeq2,
tests all three exported functions, and saves `test_volcano.pdf` to the parent
directory:

```powershell
& "C:\Apps\miniforge3\Scripts\conda.exe" run -n bioinfoR Rscript test_package.R
```

## Package structure

```
R/
  add_power.R        # core calculation; returns data frame with power, is_powered, category
  power_volcano.R    # ggplot2 volcano plot; supports ggrepel labels
  power_summary.R    # console summary table
vignettes/
  volcanoPower.Rnw   # Sweave/knitr vignette source
  volcanoPower.pdf   # compiled vignette
DESCRIPTION
NAMESPACE
LICENSE
```

## Exported functions

| Function | Description |
|---|---|
| `add_power(res, target_lfc, alpha, power_threshold)` | Adds `power`, `is_powered`, `category` columns |
| `power_volcano(res, ..., label_top)` | Returns a ggplot2 object; uses ggrepel labels if installed |
| `power_summary(res, ...)` | Prints a four-row breakdown table; returns it invisibly |

## License

MIT — see `LICENSE`.
