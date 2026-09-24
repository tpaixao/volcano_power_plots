# methods_comparison_figure.R
# ─────────────────────────────────────────────────────────────────────────────
# Blog figure: three selection strategies (significant only, fold-change
# cutoff, power-aware) across sample sizes and target effects, on the
# test_package.R simulation framework (5,000 genes, 300 truly DE with small
# effects, NB counts, DESeq2).
#
#   Panel A: true positive rate (recall of the 300 true DE genes)
#   Panel B: inflation of observed over true |log2FC| among selected true
#            positives (dashed line = honest estimate); combinations where a
#            method selects < 5 TPs on average are omitted as unstable
#
# Reads every methods_comparison_replicates_n<G>_fc<F>.csv in the working
# directory (written by methods_comparison.R), so adding sample sizes or
# targets there automatically adds them here.
#
# Output: methods_comparison_figure.png in the working directory.
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# ── load all replicate tables ─────────────────────────────────────────────────
if (!dir.exists("results")) {
  stop("Run this script from the repository root (results/ not found).")
}
files <- list.files("results",
                   "^methods_comparison_replicates_n[0-9]+_fc[0-9.]+\\.csv$")
stopifnot(length(files) > 0)

dat <- do.call(rbind, lapply(files, function(f) {
  m <- regmatches(f, regexec("n([0-9]+)_fc([0-9.]+)\\.csv$", f))[[1]]
  d <- read.csv(file.path("results", f))
  d$n_per_group <- as.integer(m[2])
  d$target_fc   <- as.numeric(m[3])
  d
}))
cat(sprintf("loaded %d files: n = %s per group | targets = %s fold\n",
            length(files),
            paste(sort(unique(dat$n_per_group)), collapse = ", "),
            paste(sort(unique(dat$target_fc)), collapse = ", ")))

method_levels <- c("Significant only", "FC filter (|lfc|>1)", "Power-aware")
method_colors <- c(
  "Significant only"    = "#4DAC26",
  "FC filter (|lfc|>1)" = "#2166AC",
  "Power-aware"         = "#DC143C"
)
dat$method <- factor(dat$method, levels = method_levels)
dat$target_label <- sprintf("Target: %g-fold effect", dat$target_fc)
dat$ratio <- dat$est_tp / dat$true_tp   # per-replicate inflation (NA if nothing selected)

# ── aggregate: mean and sd per method x n x target ────────────────────────────
# NB: metrics are aggregated SEPARATELY on purpose — aggregate()'s default
# na.action = na.omit silently drops whole rows when ANY LHS column is NA,
# and ratio is NA whenever a replicate selects nothing. Pooling them in one
# cbind() call would bias TP/TPR means toward non-empty replicates.
agg <- do.call(data.frame, aggregate(
  cbind(TPR, TP) ~ method + n_per_group + target_label, dat,
  FUN = function(x) c(mean = mean(x), sd = sd(x))))

# inflation ratio: defined only where a replicate selected true positives
agg_r <- do.call(data.frame, aggregate(
  ratio ~ method + n_per_group + target_label,
  dat[!is.na(dat$ratio), ],
  FUN = function(x) c(mean = mean(x), sd = sd(x))))
agg_r$n_ratio <- aggregate(
  ratio ~ method + n_per_group + target_label, dat,
  FUN = function(x) sum(!is.na(x)))$ratio

agg <- merge(agg, agg_r, by = c("method", "n_per_group", "target_label"), all = TRUE)
agg <- agg[order(agg$method, agg$n_per_group, agg$target_label), ]

agg_b <- agg[agg$TP.mean >= 5, ]          # drop unstable inflation estimates

n_breaks <- sort(unique(dat$n_per_group))

# ── panel A: true positive rate ────────────────────────────────────────────────
p_a <- ggplot(agg, aes(n_per_group, 100 * TPR.mean, color = method, group = method)) +
  geom_errorbar(aes(ymin = 100 * (TPR.mean - TPR.sd),
                    ymax = 100 * (TPR.mean + TPR.sd)),
                width = 0.35, linewidth = 0.5, alpha = 0.45) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.3) +
  facet_wrap(~ target_label) +
  scale_color_manual(values = method_colors, name = NULL) +
  scale_x_continuous(breaks = n_breaks) +
  labs(x = NULL, y = "True positive rate (recall, %)")

# ── panel B: winner's curse (inflation of selected TPs) ────────────────────────
p_b <- ggplot(agg_b, aes(n_per_group, ratio.mean, color = method, group = method)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.4) +
  annotate("text", x = max(n_breaks), y = 1.01, label = "honest estimate",
           hjust = 1, vjust = 0, size = 2.8, color = "grey40") +
  geom_errorbar(aes(ymin = ratio.mean - ratio.sd, ymax = ratio.mean + ratio.sd),
                width = 0.35, linewidth = 0.5, alpha = 0.45) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.3) +
  facet_wrap(~ target_label) +
  scale_color_manual(values = method_colors, name = NULL) +
  scale_x_continuous(breaks = n_breaks) +
  labs(x = "Replicates per group", y = "Observed / true |log2FC|  (selected TPs)")

# ── combine ───────────────────────────────────────────────────────────────────
pub_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

p <- (p_a / p_b +
      plot_layout(guides = "collect", heights = c(1, 1)) +
      plot_annotation(tag_levels = "A")) &
  pub_theme

out_path <- file.path("figures", "methods_comparison_figure.png")
ggsave(out_path, p, width = 9, height = 8.5, dpi = 200)
cat("Plot saved to:", out_path, "\n")

# ── console summary of what was plotted ────────────────────────────────────────
print(agg[, c("method", "target_label", "n_per_group",
              "TPR.mean", "TP.mean", "ratio.mean", "n_ratio")], digits = 3)