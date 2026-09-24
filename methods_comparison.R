# methods_comparison.R
# ─────────────────────────────────────────────────────────────────────────────
# Compare three gene-selection strategies on the test_package.R simulation
# framework (5,000 genes, 300 truly DE with small effects, NB counts,
# N_PER_GROUP vs N_PER_GROUP replicates), over N_REPS seeds (seed 42 first):
#
#   1. Significant only          padj < 0.05
#   2. Fold-change filter        padj < 0.05 & |log2FoldChange| > 1
#   3. Power-aware (this pkg)    padj < 0.05 & power >= 80% to detect the
#                                TARGET_FC-fold target effect
#
# Metrics per strategy (mean ± sd across replicates):
#   n_selected, TP, FP
#   TPR        = TP / tested truly-DE genes          (recall / sensitivity)
#   FPR        = FP / tested truly-null genes         (classical)
#   precision  = TP / n_selected                      (1 - false discovery prop.)
#   est |lfc|  = mean |observed log2FC| over selected genes
#   true |lfc| = mean |true log2FC| over the same genes
#   The true-positive-restricted pair is the clean winner's-curse readout:
#   among selected genes that are genuinely DE, how much does the observed
#   effect overstate the true one?
#
# Output: console summary + results/methods_comparison_replicates_n<G>_fc<F>.csv
# (per-replicate rows) and results/methods_comparison_summary_n<G>_fc<F>.csv,
# where <G> = N_PER_GROUP and <F> = TARGET_FC.
#
# N_REPS, N_PER_GROUP and TARGET_FC can be overridden from the shell, e.g.:
#   N_REPS=10 N_PER_GROUP=6 TARGET_FC=2 mamba run -n bioinfoR Rscript methods_comparison.R
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages(library(DESeq2))
devtools::load_all(".", quiet = TRUE)

N_REPS      <- as.integer(Sys.getenv("N_REPS",      unset = "10"))
N_PER_GROUP <- as.integer(Sys.getenv("N_PER_GROUP", unset = "3"))
TARGET_FC   <- as.numeric(Sys.getenv("TARGET_FC",   unset = "2"))
n_genes     <- 5000
n_samples   <- 2 * N_PER_GROUP
ALPHA       <- 0.05
FC_CUTOFF   <- 1
TARGET_LFC  <- log2(TARGET_FC)
POWER_THR   <- 0.80

out_tag <- sprintf("n%d_fc%.4g", N_PER_GROUP, TARGET_FC)

RESULTS_DIR <- "results"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

run_one <- function(seed) {
  set.seed(seed)

  base_means   <- round(10^runif(n_genes, 1, 4.5))
  dispersions  <- 4 / base_means + 0.05
  n_de     <- 300
  de_idx   <- sample(n_genes, n_de)
  true_lfc <- numeric(n_genes)
  true_lfc[de_idx] <- sample(c(-1, 1), n_de, replace = TRUE) *
                      runif(n_de, 0.25, 1.0)

  sim_counts <- matrix(0L, nrow = n_genes, ncol = n_samples)
  group <- factor(rep(c("ctrl", "trt"), each = n_samples / 2))
  for (i in seq_len(n_genes)) {
    mu_ctrl <- base_means[i]
    mu_trt  <- base_means[i] * 2^true_lfc[i]
    sim_counts[i, group == "ctrl"] <- rnbinom(
      sum(group == "ctrl"), mu = mu_ctrl, size = 1 / dispersions[i])
    sim_counts[i, group == "trt"] <- rnbinom(
      sum(group == "trt"),  mu = mu_trt,  size = 1 / dispersions[i])
  }
  rownames(sim_counts) <- paste0("gene_", seq_len(n_genes))
  colnames(sim_counts) <- paste0(group, "_", seq_len(n_samples))
  names(true_lfc)      <- rownames(sim_counts)

  col_data <- data.frame(condition = group, row.names = colnames(sim_counts))
  dds <- DESeqDataSetFromMatrix(sim_counts, col_data, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", "trt", "ctrl"))

  df <- add_power(res, target_lfc = TARGET_LFC,
                  alpha = ALPHA, power_threshold = POWER_THR)
  df <- df[!is.na(df$padj), ]
  df$true_lfc <- true_lfc[rownames(df)]
  df$is_de    <- df$true_lfc != 0

  sig <- df$padj < ALPHA
  selections <- list(
    "Significant only"   = sig,
    "FC filter (|lfc|>1)" = sig & abs(df$log2FoldChange) > FC_CUTOFF,
    "Power-aware"        = sig & df$is_powered
  )

  n_de_tested   <- sum(df$is_de)
  n_null_tested <- sum(!df$is_de)

  do.call(rbind, lapply(names(selections), function(m) {
    s  <- selections[[m]]
    tp <- s &  df$is_de
    fp <- s & !df$is_de
    n_sel <- sum(s); n_tp <- sum(tp); n_fp <- sum(fp)
    data.frame(
      method    = m,
      seed      = seed,
      n_sel     = n_sel,
      TP        = n_tp,
      FP        = n_fp,
      TPR       = n_tp / n_de_tested,
      FPR       = n_fp / n_null_tested,
      precision = if (n_sel > 0) n_tp / n_sel else NA_real_,
      est_all   = if (n_sel > 0) mean(abs(df$log2FoldChange[s])) else NA_real_,
      true_all  = if (n_sel > 0) mean(abs(df$true_lfc[s]))       else NA_real_,
      est_tp    = if (n_tp  > 0) mean(abs(df$log2FoldChange[tp])) else NA_real_,
      true_tp   = if (n_tp  > 0) mean(abs(df$true_lfc[tp]))       else NA_real_
    )
  }))
}

all_res <- NULL
for (i in seq_len(N_REPS)) {
  seed <- 41 + i                      # seed 42 first = dataset used in figures
  all_res <- rbind(all_res, run_one(seed))
  cat(sprintf("rep %2d/%d (seed %d) done\n", i, N_REPS, seed))
}

write.csv(all_res,
          file.path(RESULTS_DIR,
                    sprintf("methods_comparison_replicates_%s.csv", out_tag)),
          row.names = FALSE)

# ── aggregate: mean and sd per method ──────────────────────────────────────────
methods <- c("Significant only", "FC filter (|lfc|>1)", "Power-aware")
mets <- c("n_sel", "TP", "FP", "TPR", "FPR", "precision",
          "est_all", "true_all", "est_tp", "true_tp")

# each element: 2 x 10 matrix, rows = c("mean", "sd"), columns = metrics
stats <- lapply(methods, function(m) {
  d <- all_res[all_res$method == m, ]
  sapply(mets, function(v) c(mean = mean(d[[v]], na.rm = TRUE),
                             sd   = sd(d[[v]],   na.rm = TRUE)))
})
names(stats) <- methods

# wide summary table (one row per method) for the CSV
wide <- data.frame(method = methods)
for (v in mets) {
  wide[[paste0(v, ".mean")]] <- vapply(stats, function(s) s["mean", v], numeric(1))
  wide[[paste0(v, ".sd")]]   <- vapply(stats, function(s) s["sd",   v], numeric(1))
}
write.csv(wide,
          file.path(RESULTS_DIR,
                    sprintf("methods_comparison_summary_%s.csv", out_tag)),
          row.names = FALSE)

fmt <- function(mean, sd, pct = FALSE, digits = 1) {
  scale <- if (pct) 100 else 1
  sprintf("%.*f (%.*f)", digits, mean * scale, digits + 1, sd * scale)
}

cat(sprintf(
  "\n== Selection performance | %d reps, %d genes, 300 true DE, %d vs %d | target %.4g-fold, power >= %d%% ==\n",
  N_REPS, n_genes, N_PER_GROUP, N_PER_GROUP, TARGET_FC, as.integer(POWER_THR * 100)))
for (m in methods) {
  s <- stats[[m]]
  cat(sprintf(
    "%-20s selected=%-12s TP=%-12s FP=%-11s TPR=%-14s FPR=%-15s precision=%s\n",
    m,
    fmt(s["mean", "n_sel"], s["sd", "n_sel"]),
    fmt(s["mean", "TP"],    s["sd", "TP"]),
    fmt(s["mean", "FP"],    s["sd", "FP"]),
    fmt(s["mean", "TPR"],   s["sd", "TPR"],   pct = TRUE),
    fmt(s["mean", "FPR"],   s["sd", "FPR"],   pct = TRUE, digits = 3),
    fmt(s["mean", "precision"], s["sd", "precision"], pct = TRUE)
  ))
}

cat("\n== Effect size of selected targets, |log2FC| - winner's curse ==\n")
cat("(all sel = all selected genes; TP only = the genuinely DE among them;\n")
cat(" est/true > 1 = observed effects overstate the real ones)\n")
for (m in methods) {
  s <- stats[[m]]
  cat(sprintf(
    "%-20s est(all)=%-12s true(all)=%-12s est(TP)=%-12s true(TP)=%-11s est/true(TP)=%.2fx\n",
    m,
    fmt(s["mean", "est_all"],  s["sd", "est_all"],  digits = 2),
    fmt(s["mean", "true_all"], s["sd", "true_all"], digits = 2),
    fmt(s["mean", "est_tp"],   s["sd", "est_tp"],   digits = 2),
    fmt(s["mean", "true_tp"],  s["sd", "true_tp"],  digits = 2),
    s["mean", "est_tp"] / s["mean", "true_tp"]
  ))
}