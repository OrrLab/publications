#' Pairwise correlation plot for GeoMx control probes
#'
#' Produces a pairwise scatter plot matrix (ggpairs) for a set of control
#' features — IgG isotype controls or housekeeping proteins — coloured by
#' segment type. Designed for the NanoString GeoMx concordance diagnostic:
#' each lower-triangle panel shows a scatter of log2 counts between two
#' features, the diagonal shows per-segment density, and each upper-triangle
#' panel shows the overall Spearman correlation plus per-segment Spearman
#' correlations annotated in segment colours.
#'
#' Intended to replace the IgG concordance heatmap (Block B2) and HK
#' concordance heatmap (Block C3) in normalizeGeoMxProtein with the
#' GeoScript-style pairwise scatter format, which is more informative
#' because it shows the actual count relationship and segment structure
#' rather than a single summary statistic.
#'
#' @param plotMat matrix or data.frame. Features x AOIs (rows = features,
#'   cols = AOIs). Typically iggMat or hkMat extracted from the SE.
#'   Values should be raw counts — log2(x+1) transformation is applied
#'   internally. Row names must be feature names. Column names must match
#'   meta$Samples.
#' @param meta data.frame. AOI-level metadata. Must contain columns
#'   'Samples' and the column named by segmentCol. Rows need not be in
#'   the same order as plotMat columns — matching is done by Samples.
#' @param segmentCol character. Name of the column in meta that encodes
#'   segment/ROI type (e.g. "SegmentLabel", "SizeClass"). Used as the
#'   legend title and for per-group correlation annotation.
#' @param segColors named character vector. Color per segment level.
#'   Names must match all levels of meta[[segmentCol]]. Typically the
#'   segColors object already constructed in normalizeGeoMxProtein.
#' @param savePath character. Directory where the plot PNG is saved.
#'   Created if absent.
#' @param fileName character. Output file name including extension,
#'   e.g. "B2_igg_pairwise_concordance.png".
#' @param mainTitle character. Plot title shown centered above the grid,
#'   e.g. "IgG pairwise concordance — log2 counts".
#' @param width numeric. Output PNG width in inches. Default 10. Widen
#'   this (e.g. ~1.8 x number of features) when plotMat has more than a
#'   handful of features, or the per-panel annotations become unreadable.
#' @param height numeric. Output PNG height in inches. Default 8.
#'
#' @return Invisibly returns the ggpairs plot object. Primary side effect
#'   is writing the PNG to file.path(savePath, fileName).
#'
#' @details
#' ## Panel layout
#' Lower triangle: scatter plot of log2(feature A + 1) vs log2(feature B + 1),
#' points coloured by segment. The identity diagonal (slope = 1) is not
#' drawn here — see the diagonal axis labels for scale reference.
#'
#' Diagonal: density curves per segment for each feature individually.
#' Tight, overlapping distributions = feature is stable across AOIs.
#' Bimodal or segment-separated distributions = feature varies by segment
#' (relevant for HK proteins: this would indicate HK is not a valid
#' normalizer for that contrast).
#'
#' Upper triangle: Spearman correlation panel. Overall r is shown in black
#' at the top. Per-segment r values are shown below in the corresponding
#' segment colour. This is the primary concordance diagnostic:
#'   - Overall r > 0.95 and high per-segment r = features agree = both valid
#'   - Low overall r OR low r in one segment = one feature is unstable in
#'     that tissue context and should be excluded from the geomean
#'
#' ## Feature name cleaning
#' Dots in feature names (introduced by R's make.names on import) are
#' replaced with spaces for display. This does not affect computation.
#'
#' @importFrom dplyr left_join select
#' @importFrom ggplot2 ggplot aes annotate theme_void theme_bw theme xlim ylim
#'   scale_color_manual scale_fill_manual element_rect element_text
#'   element_blank labs ggsave
#' @importFrom GGally ggpairs wrap
#' @importFrom rlang as_label
#'
#' @examples
#' \dontrun{
#' ## IgG concordance plot (replaces Block B2 heatmap)
#' makeCorrPairsPlot(
#'     plotMat    = iggMat,
#'     meta       = meta,
#'     segmentCol = "SegmentLabel",
#'     segColors  = segColors,
#'     savePath   = savePath,
#'     fileName   = "B2_igg_pairwise_concordance.png",
#'     mainTitle  = "IgG pairwise concordance — log2 counts"
#' )
#'
#' }
#'
#' @export

makeCorrPairsPlot <- function(plotMat, meta, segmentCol, segColors,
                              savePath, fileName, mainTitle,
                              width=10, height=8) {
    
    library(dplyr)
    library(ggplot2)
    library(GGally)
    library(rlang)
    
    ## convert to samples x features and log-transform
    plotDf <- as.data.frame(t(plotMat))
    plotDf <- log2(plotDf + 1)
    plotDf$Samples <- rownames(plotDf)
    
    ## join metadata
    plotDf <- plotDf %>%
        left_join(
            meta %>% dplyr::select(Samples, SegmentLabel),
            by = "Samples"
        )
    
    ## feature columns only
    featureCols <- setdiff(colnames(plotDf), c("Samples", "SegmentLabel"))
    
    ## clean feature names a little for display
    displayNames <- gsub("\\.", " ", featureCols)
    colnames(plotDf)[match(featureCols, colnames(plotDf))] <- displayNames
    featureCols <- displayNames
    
    ## make sure SegmentLabel is a factor in desired order
    plotDf$SegmentLabel <- factor(plotDf$SegmentLabel, levels = names(segColors))
    
    ## custom upper panel: overall + per-group correlations
    corPanelByGroup <- function(data, mapping, digits = 2, ...) {
        
        xVar <- as_label(mapping$x)
        yVar <- as_label(mapping$y)
        
        x <- data[[xVar]]
        y <- data[[yVar]]
        grp <- data$SegmentLabel
        
        overallCor <- suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
        
        groupCors <- lapply(levels(grp), function(g) {
            idx <- grp == g
            if (sum(idx, na.rm = TRUE) < 3) return(NA_real_)
            suppressWarnings(
                cor(x[idx], y[idx], method = "spearman", use = "complete.obs")
            )
        })
        names(groupCors) <- levels(grp)
        
        p <- ggplot() +
            theme_void() +
            xlim(0, 1) +
            ylim(0, 1)
        
        ## overall correlation
        p <- p + annotate(
            "text",
            x = 0.05, y = 0.95,
            hjust = 0, vjust = 1,
            label = paste0("Corr: ", round(overallCor, digits)),
            size = 3.4,
            color = "black"
        )
        
        ## group-specific correlations
        yPos <- seq(0.82, 0.20, length.out = length(levels(grp)))
        
        for (i in seq_along(levels(grp))) {
            g <- levels(grp)[i]
            corVal <- groupCors[[g]]
            lab <- if (is.na(corVal)) {
                paste0(g, ": NA")
            } else {
                paste0(g, ": ", format(round(corVal, digits), nsmall = digits))
            }
            
            p <- p + annotate(
                "text",
                x = 0.05, y = yPos[i],
                hjust = 0, vjust = 1,
                label = lab,
                size = 3.0,
                color = segColors[g]
            )
        }
        
        p
    }
    
    ## build ggpairs plot
    p <- GGally::ggpairs(
        plotDf,
        columns = featureCols,
        mapping = aes(color = SegmentLabel, fill = SegmentLabel),
        lower = list(
            continuous = GGally::wrap(
                "points",
                alpha = 0.7,
                size = 1.2
            )
        ),
        diag = list(
            continuous = GGally::wrap(
                "densityDiag",
                alpha = 0.35
            )
        ),
        upper = list(
            continuous = corPanelByGroup
        ),
        progress = FALSE
    ) +
        scale_color_manual(values = segColors, name = segmentCol) +
        scale_fill_manual(values = segColors, name = segmentCol) +
        theme_bw(base_size = 10) +
        theme(
            strip.background = element_rect(fill = "grey90", color = "grey80"),
            panel.grid = element_blank(),
            legend.position = "right",
            plot.title = element_text(face = "bold", hjust = 0.5)
        )
    
   p <- p + labs(title=mainTitle) + theme(plot.title=element_text(face="bold", hjust = 0.5))
    
    ggsave(filename = file.path(savePath, fileName),
        plot = p,
        width = width,
        height = height,
        dpi = 300
    )
}
