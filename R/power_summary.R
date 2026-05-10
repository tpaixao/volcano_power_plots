#' Summarise power classifications from DESeq2 results
#'
#' Prints a concise breakdown of how many genes fall into each power-aware
#' category, along with mean power statistics. Useful for a quick sanity check
#' before plotting.
#'
#' @param res A `DESeqResults` object or data frame.
#' @param target_lfc Biologically meaningful log2 fold change. Default
#'   `log2(1.5)`.
#' @param alpha Significance level. Default `0.05`.
#' @param power_threshold Power threshold. Default `0.80`.
#'
#' @return The classified data frame (invisibly), so you can pipe the result
#'   into further analysis.
#' @export
#'
#' @examples
#' \dontrun{
#'   res <- results(dds)
#'   power_summary(res)
#'
#'   # Pipe into add_power for further work
#'   df <- power_summary(res, target_lfc = log2(2))
#' }
power_summary <- function(res,
                          target_lfc      = log2(1.5),
                          alpha           = 0.05,
                          power_threshold = 0.80) {

  df <- add_power(res,
                  target_lfc      = target_lfc,
                  alpha           = alpha,
                  power_threshold = power_threshold)

  total           <- nrow(df)
  has_padj        <- !is.na(df$padj)
  n_sig           <- sum(has_padj & df$padj < alpha)
  n_powered_sig   <- sum(df$category == "Significant, well-powered")
  n_unpowered_sig <- sum(df$category == "Significant, underpowered")
  n_powered_ns    <- sum(has_padj & df$padj >= alpha & df$is_powered)

  pct <- function(x, denom) sprintf("%.1f%%", 100 * x / max(denom, 1))

  cat(sprintf(
    "Target: %.3f log2FC (%.2f-fold)  |  power >= %d%%  |  padj < %.2f\n\n",
    target_lfc, 2^target_lfc, round(power_threshold * 100), alpha
  ))
  cat(sprintf("  Total genes:                   %d\n", total))
  cat(sprintf("  Significant:                   %d  (%s of total)\n",
              n_sig, pct(n_sig, total)))
  cat(sprintf("    Well-powered:                %d  (%s of significant)\n",
              n_powered_sig, pct(n_powered_sig, n_sig)))
  cat(sprintf("    Underpowered:                %d  (%s of significant)\n",
              n_unpowered_sig, pct(n_unpowered_sig, n_sig)))
  cat(sprintf("  Non-significant but powered:   %d\n", n_powered_ns))
  cat(sprintf("\n  Mean power (all genes):        %.3f\n",
              mean(df$power, na.rm = TRUE)))
  cat(sprintf("  Mean power (significant):      %.3f\n",
              mean(df$power[has_padj & df$padj < alpha], na.rm = TRUE)))

  invisible(df)
}
