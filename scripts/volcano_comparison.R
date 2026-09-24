# volcano_comparison.R
# ─────────────────────────────────────────────────────────────────────────────
# Side-by-side comparison for the blog post: traditional fold-change cutoff
# volcano vs power-aware volcano, on the same simulated dataset.
#
# Simulation parameters are identical to test_package.R (same seed -> same
# data), so the numbers quoted in the blog caption stay in sync with the test
# output.
#
# Run from the repository root.
# Output: figures/volcano_comparison.png.
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(patchwork)
})

if (!file.exists("DESCRIPTION")) {
  stop("Run this script from the repository root (the package directory).")
}
devtools::load_all(".", quiet = TRUE)

# ── Simulate count data (identical to test_package.R) ─────────────────────────
set.seed(42)

n_genes   <- 5000
n_samples <- 12  # 6 per group

base_means   <- round(10^runif(n_genes, 1, 4.5))  # counts from ~10 to ~30000
dispersions  <- 4 / base_means + 0.05             # ~0.45 at 10 counts, ~0.05 at high counts

n_de     <- 300
de_idx   <- sample(n_genes, n_de)
true_lfc <- numeric(n_genes)
true_lfc[de_idx] <- sample(c(-1, 1), n_de, replace = TRUE) *
                    runif(n_de, 0.25, 1.0)

sim_counts <- matrix(0L, nrow = n_genes, ncol = n_samples)
group      <- factor(rep(c("ctrl", "trt"), each = n_samples / 2))

for (i in seq_len(n_genes)) {
  mu_ctrl <- base_means[i]
  mu_trt  <- base_means[i] * 2^true_lfc[i]
  sim_counts[i, group == "ctrl"] <- rnbinom(
    sum(group == "ctrl"), mu = mu_ctrl, size = 1 / dispersions[i]
  )
  sim_counts[i, group == "trt"] <- rnbinom(
    sum(group == "trt"),  mu = mu_trt,  size = 1 / dispersions[i]
  )
}
rownames(sim_counts) <- paste0("gene_", seq_len(n_genes))
colnames(sim_counts) <- paste0(group, "_", seq_len(n_samples))

# ── Run DESeq2 ─────────────────────────────────────────────────────────────────
cat("Running DESeq2...\n")
col_data <- data.frame(condition = group, row.names = colnames(sim_counts))
dds <- DESeqDataSetFromMatrix(sim_counts, col_data, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "trt", "ctrl"))

# ── Shared data frame ──────────────────────────────────────────────────────────
df <- add_power(res, target_lfc = log2(1.5))
df <- df[!is.na(df$padj), ]
df$neg_log10_padj <- -log10(df$padj)

# Traditional decision rule: padj < 0.05 & |log2FC| > 1
df$trad <- ifelse(
  df$padj >= 0.05, "Not significant",
  ifelse(abs(df$log2FoldChange) > 1, "Significant, passes cutoff",
                                     "Significant, fails cutoff")
)
df$trad <- factor(df$trad, levels = c(
  "Not significant", "Significant, fails cutoff", "Significant, passes cutoff"
))

cat(sprintf(
  "Significant: %d | discarded by |lfc|>1 cutoff: %d | kept: %d\n",
  sum(df$trad != "Not significant"),
  sum(df$trad == "Significant, fails cutoff"),
  sum(df$trad == "Significant, passes cutoff")
))
cat(sprintf(
  "Power-aware: well-powered %d | underpowered %d\n",
  sum(df$category == "Significant, well-powered"),
  sum(df$category == "Significant, underpowered")
))

# ── Left panel: traditional volcano with arbitrary cutoff ──────────────────────
p_trad <- ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(color = trad, alpha = trad, size = trad)) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey30", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.4) +
  scale_color_manual(
    values = c(
      "Not significant"           = "grey70",
      "Significant, fails cutoff" = "#92C5DE",
      "Significant, passes cutoff" = "#2166AC"
    ),
    name = NULL
  ) +
  scale_alpha_manual(
    values = c(
      "Not significant"           = 0.50,
      "Significant, fails cutoff" = 0.70,
      "Significant, passes cutoff" = 0.90
    ),
    name = NULL
  ) +
  scale_size_manual(
    values = c(
      "Not significant"           = 1.0,
      "Significant, fails cutoff" = 1.8,
      "Significant, passes cutoff" = 2.2
    ),
    name = NULL
  ) +
  labs(
    title = "Traditional: arbitrary fold-change cutoff",
    x     = expression(log[2] ~ Fold ~ Change),
    y     = expression(-log[10] ~ Adjusted ~ p-value)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = "bottom",
    plot.title       = element_text(size = 11),
    panel.grid.minor = element_blank()
  )

# ── Right panel: power-aware volcano (package function) ────────────────────────
p_pow <- power_volcano(
  res,
  target_lfc = log2(1.5),
  title      = "Power-aware: per-gene power to detect 1.5x"
)

# ── Combine and save ───────────────────────────────────────────────────────────
p <- p_trad + p_pow + plot_layout(ncol = 2)

out_path <- file.path("figures", "volcano_comparison.png")
ggsave(out_path, p, width = 13, height = 6.5, dpi = 200)
cat("Plot saved to:", out_path, "\n")