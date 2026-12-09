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
