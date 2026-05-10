#' Power-aware volcano plot for DESeq2 results
#'
#' Creates a volcano plot where significant genes are colored by whether the
#' experiment had adequate statistical power to detect the specified target
#' effect. Well-powered significant genes (solid color) are more reliable than
#' underpowered significant genes (pale color), which may reflect winner's
#' curse effect size inflation.
#'
#' Gene labels require `ggrepel` (suggested dependency). If not installed,
#' the function falls back to `ggplot2::geom_text`.
#'
#' @param res A `DESeqResults` object or data frame with `log2FoldChange`,
#'   `lfcSE`, and `padj` columns.
#' @param target_lfc Biologically meaningful log2 fold change. Default
#'   `log2(1.5)`.
#' @param alpha Significance level. Default `0.05`.
#' @param power_threshold Minimum power for "adequately powered". Default
#'   `0.80`.
#' @param colors Named character vector of hex colors, one per category. Names
#'   must be `"Not significant"`, `"Significant, underpowered"`, and
#'   `"Significant, well-powered"`.
#' @param title Plot title. `NULL` generates a descriptive default.
#' @param label_top Integer. Number of well-powered significant genes to label,
#'   ranked by adjusted p-value. Default `0` (no labels). Gene names are taken
#'   from `rownames(res)`.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' \dontrun{
#'   res <- results(dds)
#'
#'   # Basic plot
#'   power_volcano(res)
#'
#'   # Stricter target and label top hits
#'   power_volcano(res, target_lfc = log2(2), power_threshold = 0.90, label_top = 20)
#'
#'   # Custom colors
#'   power_volcano(res, colors = c(
#'     "Not significant"           = "grey80",
#'     "Significant, underpowered" = "#FFC300",
#'     "Significant, well-powered" = "#C70039"
#'   ))
#'
#'   # Save
#'   p <- power_volcano(res, label_top = 15)
#'   ggplot2::ggsave("volcano.pdf", p, width = 8, height = 6)
#' }
power_volcano <- function(res,
                          target_lfc      = log2(1.5),
                          alpha           = 0.05,
                          power_threshold = 0.80,
                          colors = c(
                            "Not significant"            = "grey70",
                            "Significant, underpowered"  = "#FFB3B3",
                            "Significant, well-powered"  = "#DC143C"
                          ),
                          title     = NULL,
                          label_top = 0) {

  df <- add_power(res,
                  target_lfc      = target_lfc,
                  alpha           = alpha,
                  power_threshold = power_threshold)

  # Capture gene names from rownames before any subsetting
  gene_names <- rownames(df)
  sequential  <- identical(gene_names, as.character(seq_len(nrow(df))))
  df$.gene    <- if (is.null(gene_names) || sequential) NA_character_ else gene_names

  df <- df[!is.na(df$padj), ]
  df$neg_log10_padj <- -log10(df$padj)

  if (is.null(title)) {
    title <- sprintf(
      "Power-aware volcano plot  |  target: %.2f-fold change  |  power >= %d%%",
      2^target_lfc, round(power_threshold * 100)
    )
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = log2FoldChange, y = neg_log10_padj)) +
    ggplot2::geom_point(
      ggplot2::aes(color = category, alpha = category, size = category)
    ) +
    ggplot2::scale_color_manual(values = colors, name = NULL) +
    ggplot2::scale_alpha_manual(
      values = c(
        "Not significant"            = 0.50,
        "Significant, underpowered"  = 0.70,
        "Significant, well-powered"  = 0.90
      ),
      name = NULL
    ) +
    ggplot2::scale_size_manual(
      values = c(
        "Not significant"            = 1.0,
        "Significant, underpowered"  = 1.8,
        "Significant, well-powered"  = 2.2
      ),
      name = NULL
    ) +
    ggplot2::geom_hline(
      yintercept = -log10(alpha),
      linetype   = "dashed",
      alpha      = 0.4
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(
      title = title,
      x     = expression(log[2] ~ Fold ~ Change),
      y     = expression(-log[10] ~ Adjusted ~ p-value)
    ) +
    ggplot2::theme(
      legend.position  = "bottom",
      plot.title       = ggplot2::element_text(size = 11),
      panel.grid.minor = ggplot2::element_blank()
    )

  if (label_top > 0 && !all(is.na(df$.gene))) {
    top <- df[df$category == "Significant, well-powered", ]
    top <- top[order(top$padj), ]
    top <- head(top, label_top)

    if (nrow(top) > 0) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data         = top,
          mapping      = ggplot2::aes(label = .gene),
          size         = 3,
          max.overlaps = 20,
          show.legend  = FALSE
        )
      } else {
        message("Install ggrepel for better label placement: install.packages('ggrepel')")
        p <- p + ggplot2::geom_text(
          data         = top,
          mapping      = ggplot2::aes(label = .gene),
          size         = 3,
          hjust        = -0.1,
          check_overlap = TRUE,
          show.legend  = FALSE
        )
      }
    }
  }

  p
}
