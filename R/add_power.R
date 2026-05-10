#' Add per-gene statistical power to DESeq2 results
#'
#' Calculates the power of each gene to detect a pre-specified biologically
#' meaningful effect size, given the measurement precision reported by DESeq2.
#' Power is derived from the asymptotic normality of DESeq2's Wald test:
#' the non-centrality parameter is `target_lfc / lfcSE`, and power follows
#' directly from the standard normal CDF.
#'
#' Using a pre-specified `target_lfc` (rather than the observed fold change)
#' avoids the winner's curse: underpowered genes that happen to be significant
#' only do so with inflated observed effects, so basing power on the observed
#' effect would be circular.
#'
#' @param res A `DESeqResults` object or any data frame with columns
#'   `log2FoldChange`, `lfcSE`, and `padj`. Works with both standard
#'   `results()` output and `lfcShrink()` output.
#' @param target_lfc Biologically meaningful log2 fold change to detect.
#'   Default `log2(1.5)` (1.5-fold change). Must be positive.
#' @param alpha Significance level for power calculation. Default `0.05`.
#' @param power_threshold Minimum power to classify a gene as adequately
#'   powered. Default `0.80`.
#'
#' @return A data frame with all original columns plus:
#'   \describe{
#'     \item{power}{Per-gene power (0–1) to detect `target_lfc`.}
#'     \item{is_powered}{Logical. `TRUE` if `power >= power_threshold`.}
#'     \item{category}{Factor with three levels: `"Not significant"`,
#'       `"Significant, underpowered"`, `"Significant, well-powered"`.}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#'   res <- results(dds)
#'   df  <- add_power(res, target_lfc = log2(1.5))
#'   head(df[, c("log2FoldChange", "lfcSE", "power", "category")])
#'
#'   # Works with shrunken estimates too
#'   res_shr <- lfcShrink(dds, coef = "condition_treatment_vs_control", type = "apeglm")
#'   df_shr  <- add_power(res_shr)
#' }
add_power <- function(res,
                      target_lfc      = log2(1.5),
                      alpha           = 0.05,
                      power_threshold = 0.80) {

  df <- as.data.frame(res)

  required <- c("log2FoldChange", "lfcSE", "padj")
  missing  <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "))
  }

  if (!is.numeric(target_lfc) || length(target_lfc) != 1 || target_lfc <= 0) {
    stop("`target_lfc` must be a single positive number (log2 scale).")
  }

  z_crit   <- stats::qnorm(1 - alpha / 2)
  ncp      <- abs(target_lfc) / df$lfcSE
  df$power <- stats::pnorm(ncp - z_crit) + stats::pnorm(-ncp - z_crit)

  df$is_powered <- !is.na(df$power) & df$power >= power_threshold

  sig              <- !is.na(df$padj) & df$padj < alpha
  df$category      <- "Not significant"
  df$category[sig & !df$is_powered] <- "Significant, underpowered"
  df$category[sig &  df$is_powered] <- "Significant, well-powered"
  df$category <- factor(
    df$category,
    levels = c("Not significant",
               "Significant, underpowered",
               "Significant, well-powered")
  )

  df
}
