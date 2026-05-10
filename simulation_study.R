# simulation_study.R
# ─────────────────────────────────────────────────────────────────────────────
# Simulation study for the volcanoPower paper
#
# Produces:
#   Fig 1  – Per-gene power distribution across sample sizes
#   Fig 2  – Winner's curse: observed vs true effect size
#   Fig 3a – Precision across sample sizes, three filtering strategies
#   Fig 3b – Recall  across sample sizes, three filtering strategies
#   Fig S1 – Sensitivity to target effect size choice
#
# Results tables are cached as .rds so figures can be re-drawn without
# re-running DESeq2.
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
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

# ── global parameters ─────────────────────────────────────────────────────────

set.seed(42)

N_GENES      <- 3000
N_DE         <- 450     # 15% truly DE — realistic for a strong treatment effect
N_REPS       <- 50      # replicates per condition; enough for stable 95% CIs
ALPHA        <- 0.05
TARGET_LFC   <- log2(1.5)
POWER_THR    <- 0.80
SAMPLE_SIZES <- c(3, 5, 8, 12)

# Effect size mix: 50% small (log2FC 0.3-0.8), 50% large (1.0-2.5)
# Small effects are missed by a |lfc| > 1 fold-change filter even when real
SMALL_RANGE <- c(0.3, 0.8)
LARGE_RANGE <- c(1.0, 2.5)

# ── shared theme ──────────────────────────────────────────────────────────────

pub_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

METHOD_COLORS <- c(
  "Significant only"      = "#4DAC26",
  "Fold-change (|lfc|>1)" = "#2166AC",
  "Power-aware"           = "#DC143C"
)

METHOD_LEVELS <- c("Significant only", "Fold-change (|lfc|>1)", "Power-aware")

# ── helpers ───────────────────────────────────────────────────────────────────

simulate_dataset <- function(n_genes, n_de, n_per_group) {
  base_means  <- round(10^runif(n_genes, 1, 4.5))
  dispersions <- 4 / base_means + 0.01   # realistic RNA-seq trend

  de_idx   <- sample(n_genes, n_de)
  true_lfc <- numeric(n_genes)
  n_small  <- round(n_de * 0.5)
  effects  <- c(
    runif(n_small,        SMALL_RANGE[1], SMALL_RANGE[2]),
    runif(n_de - n_small, LARGE_RANGE[1], LARGE_RANGE[2])
  )
  effects <- effects * sample(c(-1, 1), n_de, replace = TRUE)
  true_lfc[de_idx] <- effects

  gene_names     <- paste0("gene_", seq_len(n_genes))
  names(true_lfc) <- gene_names

  group  <- factor(rep(c("ctrl", "trt"), each = n_per_group))
  counts <- matrix(0L, n_genes, n_per_group * 2)

  for (i in seq_len(n_genes)) {
    counts[i, group == "ctrl"] <- rnbinom(
      n_per_group, mu = base_means[i], size = 1 / dispersions[i]
    )
    counts[i, group == "trt"] <- rnbinom(
      n_per_group, mu = base_means[i] * 2^true_lfc[i], size = 1 / dispersions[i]
    )
  }

  rownames(counts) <- gene_names
  colnames(counts) <- paste0(as.character(group), "_", seq_along(group))

  list(counts = counts, group = group, true_lfc = true_lfc)
}

run_deseq2 <- function(counts, group) {
  cd  <- data.frame(condition = group, row.names = colnames(counts))
  dds <- DESeqDataSetFromMatrix(counts, cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  results(dds, contrast = c("condition", "trt", "ctrl"))
}

evaluate_filters <- function(res, true_lfc, alpha, target_lfc, power_thr) {
  df      <- add_power(res, target_lfc = target_lfc, alpha = alpha,
                       power_threshold = power_thr)
  tested  <- rownames(df)
  true_de <- tested[true_lfc[tested] != 0]

  called <- list(
    "Significant only"      = tested[!is.na(df$padj) & df$padj < alpha],
    "Fold-change (|lfc|>1)" = tested[!is.na(df$padj) & df$padj < alpha &
                                       abs(df$log2FoldChange) > 1],
    "Power-aware"           = tested[df$category == "Significant, well-powered"]
  )

  do.call(rbind, lapply(names(called), function(m) {
    hits <- called[[m]]
    tp   <- sum(hits %in% true_de)
    data.frame(
      method    = m,
      precision = if (length(hits) > 0) tp / length(hits) else NA_real_,
      recall    = if (length(true_de) > 0) tp / length(true_de) else NA_real_,
      n_called  = length(hits),
      stringsAsFactors = FALSE
    )
  }))
}

ci95 <- function(x) {
  x <- x[!is.na(x)]
  data.frame(mean = mean(x),
             lo   = quantile(x, 0.025),
             hi   = quantile(x, 0.975))
}

summarise_runs <- function(df) {
  do.call(rbind, lapply(
    split(df, list(df$condition, df$method), drop = TRUE),
    function(d) {
      p <- ci95(d$precision)
      r <- ci95(d$recall)
      data.frame(
        condition      = d$condition[1],
        method         = d$method[1],
        precision_mean = p$mean, precision_lo = p$lo, precision_hi = p$hi,
        recall_mean    = r$mean, recall_lo    = r$lo, recall_hi    = r$hi,
        stringsAsFactors = FALSE
      )
    }
  ))
}

# ═════════════════════════════════════════════════════════════════════════════
# Figure 1 – power distribution by sample size
# ═════════════════════════════════════════════════════════════════════════════
cat("Figure 1: power distribution\n")

fig1_data <- do.call(rbind, lapply(c(3, 6, 10), function(n) {
  cat("  n =", n, "per group\n")
  sim <- simulate_dataset(N_GENES, N_DE, n)
  res <- run_deseq2(sim$counts, sim$group)
  df  <- add_power(res, target_lfc = TARGET_LFC, alpha = ALPHA,
                   power_threshold = POWER_THR)
  data.frame(
    n_label = factor(
      paste0("n = ", n, " per group"),
      levels = paste0("n = ", c(3, 6, 10), " per group")
    ),
    power = df$power[!is.na(df$power)]
  )
}))

fig1 <- ggplot(fig1_data, aes(x = power)) +
  geom_histogram(bins = 40, fill = "steelblue", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = POWER_THR, linetype = "dashed",
             color = "red", linewidth = 0.8) +
  annotate("text", x = POWER_THR + 0.02, y = Inf, label = "80% threshold",
           hjust = 0, vjust = 1.5, color = "red", size = 3) +
  facet_wrap(~n_label, ncol = 1, scales = "free_y") +
  pub_theme +
  labs(
    x = "Statistical power",
    y = "Number of genes",
    title = sprintf("Per-gene power to detect %.2f-fold change", 2^TARGET_LFC)
  )

ggsave(file.path(OUT_DIR, "fig1_power_distribution.pdf"),
       fig1, width = 5, height = 6)
cat("  -> fig1_power_distribution.pdf\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 2 – winner's curse (single run, n = 6 per group)
# ═════════════════════════════════════════════════════════════════════════════
cat("Figure 2: winner's curse\n")

sim2 <- simulate_dataset(N_GENES, N_DE, 3)
res2 <- run_deseq2(sim2$counts, sim2$group)
df2  <- add_power(res2, target_lfc = TARGET_LFC, alpha = ALPHA,
                  power_threshold = POWER_THR)

# True effects for tested genes
df2$true_lfc <- sim2$true_lfc[rownames(df2)]

# Keep only significant true positives
wc <- df2[
  !is.na(df2$padj) & df2$padj < ALPHA &
  !is.na(df2$true_lfc) & df2$true_lfc != 0,
]
wc$power_label <- ifelse(
  wc$category == "Significant, well-powered", "Well-powered", "Underpowered"
)

# Bias statistics for subtitle
bias_up <- mean(abs(wc$log2FoldChange[wc$power_label == "Underpowered"]) -
                abs(wc$true_lfc[wc$power_label == "Underpowered"]),
                na.rm = TRUE)
bias_pw <- mean(abs(wc$log2FoldChange[wc$power_label == "Well-powered"]) -
                abs(wc$true_lfc[wc$power_label == "Well-powered"]),
                na.rm = TRUE)

lim <- max(abs(c(wc$log2FoldChange, wc$true_lfc)), na.rm = TRUE) * 1.05

fig2 <- ggplot(wc, aes(x = true_lfc, y = log2FoldChange, color = power_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray40", linewidth = 0.6) +
  geom_point(alpha = 0.75, size = 2) +
  scale_color_manual(
    values = c("Well-powered" = "#DC143C", "Underpowered" = "#FFB3B3"),
    labels = c(
      "Underpowered" = sprintf("Underpowered  (mean bias = +%.2f)", bias_up),
      "Well-powered"  = sprintf("Well-powered  (mean bias = +%.2f)", bias_pw)
    )
  ) +
  coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  pub_theme +
  labs(
    x        = expression("True" ~ log[2] ~ "fold change"),
    y        = expression("Observed" ~ log[2] ~ "fold change"),
    title    = "Winner's curse in underpowered discoveries",
    subtitle = sprintf(
      "Significant true positives, n = 3 per group, target = %.2f-fold",
      2^TARGET_LFC
    )
  )

ggsave(file.path(OUT_DIR, "fig2_winners_curse.pdf"),
       fig2, width = 5.5, height = 5)
cat("  -> fig2_winners_curse.pdf\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 3 – precision and recall across sample sizes
# ═════════════════════════════════════════════════════════════════════════════
cache_fig3 <- file.path(CACHE_DIR, "fig3_data.rds")

if (file.exists(cache_fig3)) {
  cat("Figure 3: loading cached results\n")
  fig3_data <- readRDS(cache_fig3)
} else {
  cat("Figure 3: running", N_REPS, "replicates x", length(SAMPLE_SIZES),
      "sample sizes\n")
  rows <- list()

  for (n in SAMPLE_SIZES) {
    cat("  n =", n, "per group: ")
    for (r in seq_len(N_REPS)) {
      if (r %% 10 == 0) cat(r, "")
      sim <- simulate_dataset(N_GENES, N_DE, n)
      res <- tryCatch(run_deseq2(sim$counts, sim$group), error = function(e) NULL)
      if (is.null(res)) next

      m <- evaluate_filters(res, sim$true_lfc, ALPHA, TARGET_LFC, POWER_THR)
      m$condition <- n
      m$rep       <- r
      rows[[length(rows) + 1]] <- m
    }
    cat("\n")
  }

  fig3_data <- do.call(rbind, rows)
  saveRDS(fig3_data, cache_fig3)
}

fig3_data$method <- factor(fig3_data$method, levels = METHOD_LEVELS)
fig3_summ <- summarise_runs(fig3_data)
fig3_summ$method <- factor(fig3_summ$method, levels = METHOD_LEVELS)

p3a <- ggplot(fig3_summ,
              aes(x = condition, y = precision_mean, color = method, fill = method)) +
  geom_ribbon(aes(ymin = precision_lo, ymax = precision_hi),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  scale_color_manual(values = METHOD_COLORS) +
  scale_fill_manual(values  = METHOD_COLORS) +
  scale_x_continuous(breaks = SAMPLE_SIZES) +
  coord_cartesian(ylim = c(0, 1)) +
  pub_theme +
  labs(x = "Samples per group", y = "Precision (PPV)", title = "Precision")

p3b <- ggplot(fig3_summ,
              aes(x = condition, y = recall_mean, color = method, fill = method)) +
  geom_ribbon(aes(ymin = recall_lo, ymax = recall_hi),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  scale_color_manual(values = METHOD_COLORS) +
  scale_fill_manual(values  = METHOD_COLORS) +
  scale_x_continuous(breaks = SAMPLE_SIZES) +
  coord_cartesian(ylim = c(0, 1)) +
  pub_theme +
  labs(x = "Samples per group", y = "Recall (sensitivity)", title = "Recall")

ggsave(file.path(OUT_DIR, "fig3a_precision.pdf"), p3a, width = 5, height = 4)
ggsave(file.path(OUT_DIR, "fig3b_recall.pdf"),    p3b, width = 5, height = 4)
cat("  -> fig3a_precision.pdf, fig3b_recall.pdf\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# Figure S1 – sensitivity to target effect size (n = 6 fixed)
# ═════════════════════════════════════════════════════════════════════════════
cache_s1 <- file.path(CACHE_DIR, "figs1_data.rds")

TARGET_LFCS   <- c(log2(1.2), log2(1.5), log2(2.0))
TARGET_LABELS <- c("1.2-fold", "1.5-fold", "2.0-fold")
N_S1          <- 6

if (file.exists(cache_s1)) {
  cat("Figure S1: loading cached results\n")
  figs1_data <- readRDS(cache_s1)
} else {
  cat("Figure S1: running", N_REPS, "replicates x", length(TARGET_LFCS),
      "target effects\n")
  rows <- list()

  for (ti in seq_along(TARGET_LFCS)) {
    cat("  target:", TARGET_LABELS[ti], ": ")
    for (r in seq_len(N_REPS)) {
      if (r %% 10 == 0) cat(r, "")
      sim <- simulate_dataset(N_GENES, N_DE, N_S1)
      res <- tryCatch(run_deseq2(sim$counts, sim$group), error = function(e) NULL)
      if (is.null(res)) next

      m <- evaluate_filters(res, sim$true_lfc, ALPHA, TARGET_LFCS[ti], POWER_THR)
      m$condition <- TARGET_LABELS[ti]
      m$rep       <- r
      rows[[length(rows) + 1]] <- m
    }
    cat("\n")
  }

  figs1_data <- do.call(rbind, rows)
  saveRDS(figs1_data, cache_s1)
}

figs1_data$method    <- factor(figs1_data$method, levels = METHOD_LEVELS)
figs1_data$condition <- factor(figs1_data$condition, levels = TARGET_LABELS)
figs1_summ <- summarise_runs(figs1_data)
figs1_summ$method    <- factor(figs1_summ$method, levels = METHOD_LEVELS)
figs1_summ$condition <- factor(figs1_summ$condition, levels = TARGET_LABELS)

# Long format for faceting
figs1_long <- rbind(
  data.frame(condition = figs1_summ$condition, method = figs1_summ$method,
             metric = "Precision",
             mean = figs1_summ$precision_mean,
             lo   = figs1_summ$precision_lo,
             hi   = figs1_summ$precision_hi),
  data.frame(condition = figs1_summ$condition, method = figs1_summ$method,
             metric = "Recall",
             mean = figs1_summ$recall_mean,
             lo   = figs1_summ$recall_lo,
             hi   = figs1_summ$recall_hi)
)

figs1 <- ggplot(figs1_long,
                aes(x = condition, y = mean, color = method, fill = method,
                    group = method)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  facet_wrap(~metric, ncol = 2) +
  scale_color_manual(values = METHOD_COLORS) +
  scale_fill_manual(values  = METHOD_COLORS) +
  coord_cartesian(ylim = c(0, 1)) +
  pub_theme +
  labs(
    x        = "Target fold change",
    y        = "Value",
    title    = "Sensitivity to target effect size",
    subtitle = sprintf("n = %d per group, power threshold = %d%%",
                       N_S1, round(POWER_THR * 100))
  )

ggsave(file.path(OUT_DIR, "figs1_sensitivity.pdf"),
       figs1, width = 7, height = 4)
cat("  -> figs1_sensitivity.pdf\n\n")

cat("Done. All figures saved to:", OUT_DIR, "\n")
