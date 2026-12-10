#' Read a GeoMx DSP differential expression table from Excel
#'
#' Reads the first sheet of a DE result exported to Excel from the GeoMx DSP
#' software (the DE tables made in the DSP software, used for comparison by
#' the task pathwayDe). The layout expected: 6 lines before the table, then
#' a header line, then 8 columns in this order: target tag, target group,
#' gene, log2 fold change, p-value, adjusted p-value, -log10 p-value and
#' -log10 adjusted p-value.
#'
#' @param path character. Path of the .xlsx file.
#'
#' @return data.frame with columns target_tag, target_group, gene, log2fc,
#'   pvalue, adj_pvalue, neg_log10_p and neg_log10_adjp; log2fc and pvalue
#'   are numeric, and rows without a gene name are dropped.
#'
#' @export
readDeFile <- function(path) {
  df <- read_excel(path, sheet = 1, skip = 6, col_names = FALSE)
  colnames(df) <- c("target_tag", "target_group", "gene", "log2fc",
                    "pvalue", "adj_pvalue", "neg_log10_p", "neg_log10_adjp")
  df <- df[-1, ]   # drop header row read as data
  df <- df[!is.na(df$gene), ]
  df$log2fc <- as.numeric(df$log2fc)
  df$pvalue <- as.numeric(df$pvalue)
  df
}
