# real_data_validation.R
# ─────────────────────────────────────────────────────────────────────────────
# Real-data validation of power-aware filtering using the Schurch et al. 2016
# S. cerevisiae dataset (ENA: ERP004763; doi:10.6084/m9.figshare.1425503).
#
# Strategy:
#   1. Download WT and snf2 raw counts (48 biological replicates each).
#   2. Run DESeq2 on all replicates -> ground-truth DEGs (padj < 0.001).
#   3. Subsample n = 3, 5, 8, 12 replicates per group (50 draws each).
#   4. For each subsample, run DESeq2 and apply three filters:
#        Significant only    (padj < 0.05)
#        Fold-change filter  (padj < 0.05 & |lfc| > 1)
#        Power-aware filter  (padj < 0.05 & power >= 80%)
#   5. Report recall (sensitivity) against ground truth.
#
# Output: simulation_figures/figs2_real_data_recall.pdf
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(ggplot2))

devtools::load_all(
  "C:/Users/tpaixao/IGC/power_volcano_plot/volcanoPower",
  quiet = TRUE
)

# ── directories ───────────────────────────────────────────────────────────────

OUT_DIR   <- "C:/Users/tpaixao/IGC/power_volcano_plot/simulation_figures"
CACHE_DIR <- file.path(OUT_DIR, "cache")
DATA_DIR  <- file.path(CACHE_DIR, "schurch")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

# ── parameters ────────────────────────────────────────────────────────────────

set.seed(42)

ALPHA        <- 0.05
TARGET_LFC   <- log2(1.5)
POWER_THR    <- 0.80
SAMPLE_SIZES <- c(3, 5, 8, 12)
N_REPS       <- 50
GT_ALPHA     <- 0.001   # strict threshold for ground-truth DEGs (all replicates)

METHOD_COLORS <- c(
  "Significant only"      = "#4DAC26",
  "Fold-change (|lfc|>1)" = "#2166AC",
  "Power-aware"           = "#DC143C"
)
METHOD_LEVELS <- c("Significant only", "Fold-change (|lfc|>1)", "Power-aware")

pub_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

# ── download raw counts from FigShare ─────────────────────────────────────────

wt_file   <- file.path(DATA_DIR, "WT_raw.tsv")
snf2_file <- file.path(DATA_DIR, "Snf2_raw.tsv")

if (!file.exists(wt_file)) {
  cat("Downloading WT counts from FigShare...\n")
  download.file(
    "https://ndownloader.figshare.com/files/3338096",
    wt_file, mode = "wb", quiet = TRUE
  )
}
if (!file.exists(snf2_file)) {
  cat("Downloading Snf2 counts from FigShare...\n")
  download.file(
    "https://ndownloader.figshare.com/files/3338105",
    snf2_file, mode = "wb", quiet = TRUE
  )
}

# ── load and combine ──────────────────────────────────────────────────────────

cat("Loading count data...\n")
wt   <- read.table(wt_file,   header = TRUE, row.names = 1,
                   sep = "\t", check.names = FALSE)
snf2 <- read.table(snf2_file, header = TRUE, row.names = 1,
                   sep = "\t", check.names = FALSE)

common_genes <- intersect(rownames(wt), rownames(snf2))
wt   <- wt[common_genes, ]
snf2 <- snf2[common_genes, ]

n_wt   <- ncol(wt)
n_snf2 <- ncol(snf2)
cat(sprintf("WT replicates: %d | Snf2 replicates: %d | Genes: %d\n",
            n_wt, n_snf2, length(common_genes)))

colnames(wt)   <- paste0("WT_",   seq_len(n_wt))
colnames(snf2) <- paste0("Snf2_", seq_len(n_snf2))
counts_all <- cbind(as.matrix(wt), as.matrix(snf2))
group_all  <- factor(c(rep("WT", n_wt), rep("Snf2", n_snf2)))

# ── ground truth: DESeq2 on all replicates ────────────────────────────────────

cache_gt <- file.path(CACHE_DIR, "schurch_ground_truth.rds")

if (file.exists(cache_gt)) {
  cat("Loading cached ground truth...\n")
  gt <- readRDS(cache_gt)
} else {
  cat("Computing ground truth (DESeq2 on all", n_wt + n_snf2, "samples)...\n")
  cd  <- data.frame(condition = group_all, row.names = colnames(counts_all))
  dds <- DESeqDataSetFromMatrix(counts_all, cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res_full <- results(dds, contrast = c("condition", "Snf2", "WT"))
  gt <- list(
    ground_truth = rownames(res_full)[
      !is.na(res_full$padj) & res_full$padj < GT_ALPHA
    ],
    res_full = as.data.frame(res_full)
  )
  saveRDS(gt, cache_gt)
}

ground_truth <- gt$ground_truth
cat(sprintf("Ground truth: %d DEGs (padj < %.3f, all replicates)\n\n",
            length(ground_truth), GT_ALPHA))

# ── helpers ───────────────────────────────────────────────────────────────────

run_deseq2_real <- function(sub_counts, sub_group) {
  cd  <- data.frame(condition = sub_group, row.names = colnames(sub_counts))
  dds <- DESeqDataSetFromMatrix(sub_counts, cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  results(dds, contrast = c("condition", "Snf2", "WT"))
}

evaluate_real <- function(res, ground_truth, alpha, target_lfc, power_thr) {
  df      <- add_power(res, target_lfc = target_lfc, alpha = alpha,
                       power_threshold = power_thr)
  tested  <- rownames(df)
  true_de <- intersect(tested, ground_truth)

  called <- list(
    "Significant only"      = tested[!is.na(df$padj) & df$padj < alpha],
    "Fold-change (|lfc|>1)" = tested[!is.na(df$padj) & df$padj < alpha &
                                       abs(df$log2FoldChange) > 1],
    "Power-aware"           = tested[df$category == "Significant, well-powered"]
  )

  n_true <- length(true_de)
  do.call(rbind, lapply(names(called), function(m) {
    hits <- called[[m]]
    tp   <- sum(hits %in% true_de)
    data.frame(
      method   = m,
      recall   = if (n_true > 0) tp / n_true else NA_real_,
      n_called = length(hits),
      n_true   = n_true,
      stringsAsFactors = FALSE
    )
  }))
}

ci95 <- function(x) {
  x <- x[!is.na(x)]
  data.frame(mean = mean(x), lo = quantile(x, 0.025), hi = quantile(x, 0.975))
}

# ── subsampling loop ──────────────────────────────────────────────────────────

cache_sub <- file.path(CACHE_DIR, "schurch_subsampling.rds")

if (file.exists(cache_sub)) {
  cat("Loading cached subsampling results...\n")
  sub_data <- readRDS(cache_sub)
} else {
  cat("Subsampling: ", N_REPS, "replicates x", length(SAMPLE_SIZES),
      "sample sizes\n")
  rows <- list()

  for (n in SAMPLE_SIZES) {
    # Can't subsample more than available replicates
    if (n > min(n_wt, n_snf2)) {
      cat(sprintf("  n = %d: skipped (only %d replicates available)\n",
                  n, min(n_wt, n_snf2)))
      next
    }
    cat("  n =", n, "per group: ")

    for (r in seq_len(N_REPS)) {
      if (r %% 10 == 0) cat(r, "")

      idx_wt   <- sample(n_wt,   n)
      idx_snf2 <- sample(n_snf2, n)

      sub_counts <- cbind(
        counts_all[, paste0("WT_",   idx_wt),   drop = FALSE],
        counts_all[, paste0("Snf2_", idx_snf2), drop = FALSE]
      )
      sub_group <- factor(c(rep("WT", n), rep("Snf2", n)))
      colnames(sub_counts) <- c(
        paste0("WT_",   seq_len(n)),
        paste0("Snf2_", seq_len(n))
      )

      res <- tryCatch(
        run_deseq2_real(sub_counts, sub_group),
        error = function(e) NULL
      )
      if (is.null(res)) next

      m        <- evaluate_real(res, ground_truth, ALPHA, TARGET_LFC, POWER_THR)
      m$n_grp  <- n
      m$rep    <- r
      rows[[length(rows) + 1]] <- m
    }
    cat("\n")
  }

  sub_data <- do.call(rbind, rows)
  saveRDS(sub_data, cache_sub)
}

# ── summarise ─────────────────────────────────────────────────────────────────

sub_data$method <- factor(sub_data$method, levels = METHOD_LEVELS)

sub_summ <- do.call(rbind, lapply(
  split(sub_data, list(sub_data$n_grp, sub_data$method), drop = TRUE),
  function(d) {
    r <- ci95(d$recall)
    data.frame(
      n_grp       = d$n_grp[1],
      method      = d$method[1],
      recall_mean = r$mean,
      recall_lo   = r$lo,
      recall_hi   = r$hi,
      stringsAsFactors = FALSE
    )
  }
))
sub_summ$method <- factor(sub_summ$method, levels = METHOD_LEVELS)

# ── figure ────────────────────────────────────────────────────────────────────

fig <- ggplot(sub_summ,
              aes(x = n_grp, y = recall_mean, color = method, fill = method)) +
  geom_ribbon(aes(ymin = recall_lo, ymax = recall_hi),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  scale_color_manual(values = METHOD_COLORS) +
  scale_fill_manual(values  = METHOD_COLORS) +
  scale_x_continuous(breaks = SAMPLE_SIZES) +
  coord_cartesian(ylim = c(0, 1)) +
  pub_theme +
  labs(
    x        = "Samples per group",
    y        = "Recall (vs. full-dataset ground truth)",
    title    = "Real-data validation: recall of ground-truth DEGs",
    subtitle = sprintf(
      "S. cerevisiae WT vs snf2 (Schurch et al. 2016); %d subsampling draws per n",
      N_REPS
    )
  )

out_path <- file.path(OUT_DIR, "figs2_real_data_recall.pdf")
ggsave(out_path, fig, width = 5.5, height = 4)
cat("-> figs2_real_data_recall.pdf\n\n")

# ── console summary ───────────────────────────────────────────────────────────

cat("Summary (mean recall across", N_REPS, "draws):\n")
for (sz in SAMPLE_SIZES) {
  d <- sub_summ[sub_summ$n_grp == sz, ]
  if (nrow(d) == 0) next
  cat(sprintf("  n = %2d per group:\n", sz))
  for (m in METHOD_LEVELS) {
    row <- d[as.character(d$method) == m, ]
    if (nrow(row) == 0) next
    cat(sprintf("    %-30s recall = %.1f%% [%.1f%%–%.1f%%]\n",
                m, row$recall_mean * 100, row$recall_lo * 100,
                row$recall_hi * 100))
  }
}

cat("\nDone.\n")
