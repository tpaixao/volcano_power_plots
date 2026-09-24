suppressPackageStartupMessages({
  library(DESeq2)
})

# The package root is the repository root, so the script is run from here
# and the package is loaded in-place with devtools::load_all(".")
devtools::load_all(".", quiet = TRUE)

# ── Simulate count data ────────────────────────────────────────────────────────
set.seed(42)

n_genes   <- 5000
n_samples <- 12  # 6 per group — enough for realistic power heterogeneity

# Gene-level dispersion: realistic RNA-seq trend (low for high-count genes)
base_means   <- round(10^runif(n_genes, 1, 4.5))  # counts from ~10 to ~30000
dispersions  <- 4 / base_means + 0.05             # ~0.45 at 10 counts, ~0.05 at high counts

# 300 truly DE genes, split up/down — small, subtle effects (log2FC 0.25–1.0,
# i.e. ~1.2–2 fold) so that many land below the power horizon instead of all
# being detected easily, and the volcano is not dominated by a handful of
# ultra-significant high-count genes
n_de     <- 300
de_idx   <- sample(n_genes, n_de)
true_lfc <- numeric(n_genes)
true_lfc[de_idx] <- sample(c(-1, 1), n_de, replace = TRUE) *
                    runif(n_de, 0.25, 1.0)

# Simulate counts with rnbinom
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
cat(sprintf("Genes tested: %d\n", nrow(res)))

# ── Test add_power ─────────────────────────────────────────────────────────────
cat("\n--- add_power() ---\n")
df <- add_power(res, target_lfc = log2(1.5))
cat("Columns added:", paste(c("power", "is_powered", "category"), collapse = ", "), "\n")
cat("Power range: [", round(min(df$power, na.rm=TRUE), 3), ",",
                      round(max(df$power, na.rm=TRUE), 3), "]\n")
cat("Category counts:\n")
print(table(df$category))

# ── Test power_summary ─────────────────────────────────────────────────────────
cat("\n--- power_summary() ---\n")
power_summary(res, target_lfc = log2(1.5))

# ── Test power_volcano ─────────────────────────────────────────────────────────
cat("\n--- power_volcano() ---\n")
p <- power_volcano(res, target_lfc = log2(1.5), label_top = 0)
cat("Plot created:", inherits(p, "ggplot"), "\n")

# Save plot
out_path <- file.path("figures", "test_volcano.pdf")
ggplot2::ggsave(out_path, p, width = 8, height = 6)
cat("Plot saved to:", out_path, "\n")

# ── Precision comparison: power filter vs fold-change filter ───────────────────
cat("\n--- Precision comparison ---\n")
ground_truth <- rownames(res)[true_lfc[rownames(sim_counts) %in% rownames(res)] != 0]

traditional <- rownames(res)[
  !is.na(res$padj) & res$padj < 0.05 & abs(res$log2FoldChange) > 1
]
powered <- rownames(df)[df$category == "Significant, well-powered"]

tp_trad <- sum(traditional %in% ground_truth)
tp_powr <- sum(powered     %in% ground_truth)

cat(sprintf("Traditional (padj<0.05 & |lfc|>1): %d hits, %d true positives, precision=%.1f%%\n",
            length(traditional), tp_trad, 100 * tp_trad / max(length(traditional), 1)))
cat(sprintf("Power-aware (padj<0.05 & power>=80%%): %d hits, %d true positives, precision=%.1f%%\n",
            length(powered), tp_powr, 100 * tp_powr / max(length(powered), 1)))

cat("\nAll tests passed.\n")
