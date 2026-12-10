#' Draw a volcano plot from a DE result
#'
#' Produces a publication-ready volcano plot (-log10 FDR vs log2FC) from a
#' differential expression table, with significant proteins/genes coloured and
#' labelled. Saves directly to disk via ggsave().
#'
#' @param tab data.frame. Output of limma or edgeR::topTable() with at minimum the
#'   following columns:
#'   - \code{logFC}: log2 fold change (positive = higher in grp1)
#'   - \code{FDR}: adjusted p-value (or whatever column \code{pvCol} names --
#'     see that param). NOTE: limma returns this column as
#'     \code{adj.P.Val} — rename before passing:
#'     \code{tab$FDR <- tab$adj.P.Val}
#'   Row names must be feature identifiers (gene symbols, protein names).
#' @param pvCol character. Name of the column in \code{tab} to threshold/
#'   plot against. Default \code{"FDR"} (unchanged behavior for every
#'   existing caller). Pass \code{"P.Value"} to make a NOMINAL-p volcano
#'   instead -- e.g. when nothing survives BH correction and the raw
#'   p-value distribution is the thing worth showing (exploratory, not a
#'   significance claim; the y-axis label switches to
#'   \code{-log10(P.Value)} automatically so the plot doesn't mislabel a
#'   nominal p-value as FDR). Added 2026-08-30.
#' @param grp1 character. Name of the numerator group in the contrast
#'   (e.g. \code{"Big"}). Used in axis labels, title, and legend.
#' @param grp2 character. Name of the denominator group in the contrast
#'   (e.g. \code{"Ctrl"}). Used in axis labels and title.
#' @param pvThreshold numeric. FDR threshold for significance. Points with
#'   \code{FDR < pvThreshold} are coloured; a horizontal dashed red line is
#'   drawn at \code{-log10(pvThreshold)}. Typically 0.05 or 0.01.
#' @param subtitleText character. Free-text subtitle displayed below the plot
#'   title. Use this to record the model specification, normalisation method,
#'   and batch variable so the plot is self-documenting. Example:
#'   \code{"Protein | log2counts + logAOISurfaceArea | batch = SlideName"}.
#' @param outFile character. Full file path for the output PNG, including
#'   filename and \code{.png} extension. Parent directory must exist.
#' @param upDownSuffix character. Optional string appended to the plot title
#'   after the contrast label. Useful for distinguishing model variants in
#'   batch outputs (e.g. \code{" | area-adjusted"}). Default \code{""}.
#' @param log2fcCutoff numeric >= 0. Extra |log2FC| requirement (on top of
#'   \code{FDR < pvThreshold}) for a point to count as Up/Down rather than
#'   Not significant. Default 0 (color by FDR and sign alone -- unchanged
#'   from the original behavior).
#' @param labelLfcThresh numeric. Features are text-labelled when
#'   \code{FDR < pvThreshold & abs(logFC) > labelLfcThresh}. Default 0.3
#'   (unchanged from the original hardcoded value).
#' @param width,height,dpi PNG dimensions (inches) and resolution. Defaults
#'   9 x 8in @ 600dpi -- publication/journal quality (e.g. Acta
#'   Neuropathologica's 600dpi minimum for color+text "combination" art);
#'   was 7 x 7in @ 300dpi.
#' @param pointSize size of the volcano points. Default 1.8 (was 0.5 --
#'   bumped so points read clearly at publication size/dpi).
#' @param baseFontSize point size ggplot2::theme_bw()'s \code{base_size} --
#'   drives axis title/text scale. Default 16 (was 12).
#' @param titleFontSize point size for the plot title. Default 18.
#' @param subtitleFontSize point size for the subtitle. Default 12 (was 8).
#' @param labelFontSize point size for the ggrepel feature-name labels.
#'   Default 5 (was 3).
#' @param labelSeed integer. Seed for ggrepel's label placement, so labels
#'   land in the same place on every run, whatever ran before. Default 42.
#'   NA uses R's random state (positions then vary between runs). The label
#'   search is also ended by its step count, not by time (max.time = 60).
#' @param legendFontSize point size for the legend text. Default 13.
#' @param showGrid logical. Draw panel gridlines? Default FALSE --
#'   publication figures read cleaner without them (was TRUE/theme_bw
#'   default). Set TRUE to restore the original gridded look.
#' @param highlightGenes character vector or NULL (default). Feature names
#'   (matching \code{rownames(tab)}) to visually call out with a black
#'   ring around the point (drawn on top of the normal Up/Down/NS
#'   coloring, which is left unchanged for these points -- direction is
#'   still readable) and an ALWAYS-drawn text label, regardless of
#'   \code{labelLfcThresh}. Use this to show a curated subset (e.g. a
#'   Venn-diagram region) in the context of the FULL tested panel, rather
#'   than plotting just that subset alone (which would drop the
#'   background NS cloud a volcano plot needs to be readable, since a
#'   pre-filtered subset is significant by construction). Default NULL
#'   keeps the original behavior exactly.
#' @param labelTopN integer or NULL (default). When set, ONLY the top
#'   \code{labelTopN} significant features BY \code{pvCol} (smallest
#'   p-value first) in EACH direction (up to \code{labelTopN} up, up to
#'   \code{labelTopN} down) get a text label -- overrides
#'   \code{labelLfcThresh}'s "label every significant point past this
#'   |logFC|" rule, which gets illegibly crowded once a contrast has many
#'   dozens of significant hits (found 2026-09-08 on a Cohort DE with 86
#'   significant proteins). Ignored when \code{highlightGenes} is set (that
#'   argument's own curated-label list takes priority). No ring/highlight
#'   drawn for these points -- \code{labelTopN} only trims WHICH points get
#'   text, it doesn't add \code{highlightGenes}'s visual call-out. Default
#'   NULL keeps the original labelLfcThresh-based behavior exactly.
#' @param labelGenes character vector or NULL (default). Exact features to
#'   text-label, with NO ring (unlike \code{highlightGenes}). Overrides
#'   \code{labelTopN} and \code{labelLfcThresh}. Added 2026-12-08 for the
#'   plaque paper Fig 7E (top 10 genes by p-value).
#' @param upColor,downColor,nsColor point colours for Up / Down / Not
#'   significant. Defaults keep the original look.
#' @param pointAlpha point transparency. Default 0.7 (original).
#' @param hlineColor colour of the dashed threshold line. Default "red".
#' @param showVline draw the grey vertical line at logFC 0? Default TRUE.
#' @param showTitle draw the title and subtitle? Default TRUE.
#' @param classicAxes logical. TRUE draws only the left and bottom axis
#'   lines (no panel box), as in the paper figures. Default FALSE.
#' @param xLab,yLab axis titles (character or plotmath expression). NULL
#'   (default) keeps the automatic titles.
#' @param legendLabels named character vector with names "up", "down", "ns"
#'   giving the legend text (no counts). NULL (default) keeps
#'   "Up in grp1 (n=..)" etc.
#' @param legendOrder order of the legend keys, any order of "up", "down",
#'   "ns". Default c("up", "down", "ns") (original).
#' @param legendPosition legend position. Default "top" (original).
#' @param labelFontFace font face of the feature labels, e.g. "italic" for
#'   gene symbols. Default "plain".
#'
#' Paper style used for Fig 7E (plaque paper, 2026-12-08):
#' \preformatted{
#'   makeVolcano(..., pvCol="P.Value", labelGenes=top10,
#'       upColor="#AE3A3C", downColor="#2E5BA0", nsColor="#AAAAAA",
#'       pointAlpha=1, hlineColor="black", showVline=FALSE, showTitle=FALSE,
#'       classicAxes=TRUE, xLab="Log2FC", yLab=quote(-log[10]("p-value")),
#'       legendLabels=c(up="Upregulated in plaque center",
#'                      down="Downregulated in plaque center",
#'                      ns="Not significant"),
#'       legendOrder=c("down", "ns", "up"), legendPosition="bottom",
#'       labelFontFace="italic")
#' }
#'
#' @return NULL invisibly. Called for its side effect of writing a PNG to disk.
#'
#' @details
#' **What "Up"/"Down" mean:** always relative to \code{grp1} -- "Up in
#' grp1" = higher log2FC (abundance/expression) in grp1 than grp2; "Down in
#' grp1" = lower in grp1 than grp2. If \code{grp1} contains "ctrl" (any
#' case), the function swaps grp1/grp2 and flips the sign of logFC first,
#' so Up/Down always describes the non-Ctrl (typically disease/treatment)
#' group relative to Ctrl, never the reverse -- pass grp1/grp2 in either
#' order and the plot's Up/Down meaning stays consistent.
#'
#' **Colouring logic:**
#' Points are coloured in three categories:
#' - Red ("Up in grp1"): \code{FDR < pvThreshold & logFC > log2fcCutoff}
#' - Blue ("Down in grp1"): \code{FDR < pvThreshold & logFC < -log2fcCutoff}
#' - Transparent grey ("Not significant"): all other points
#'
#' **Label logic:**
#' Feature names are labelled when
#' \code{FDR < pvThreshold & abs(logFC) > labelLfcThresh} (see
#' \code{labelLfcThresh} param -- was a hardcoded 0.3 cutoff).
#'
#' **limma compatibility:**
#' limma's \code{topTable()} returns \code{adj.P.Val}, not \code{FDR}.
#' This function requires \code{tab$FDR}. Always rename before calling:
#' \preformatted{
#'   tab$FDR <- tab$adj.P.Val
#'   makeVolcano(tab, ...)
#' }
#'
#' @examples
#' \dontrun{
#' ## Typical usage after deLimma()
#' tab <- deResults$deRes[["BigvsCtrl"]][["all"]]
#' tab$FDR <- tab$adj.P.Val
#'
#' makeVolcano(
#'     tab          = tab,
#'     grp1         = "Big",
#'     grp2         = "Ctrl",
#'     pvThreshold  = 0.05,
#'     subtitleText = "Protein | log2counts + logAOISurfaceArea | batch = SlideName",
#'     outFile      = file.path(savePath, "volcano_BigvsCtrl.png"))
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline labs
#'   theme_bw theme element_text scale_color_manual ggsave
#' @importFrom ggrepel geom_text_repel
#'
#' @export


makeVolcano <- function(tab, grp1, grp2, pvThreshold, subtitleText,
                        outFile, upDownSuffix = "",
                        log2fcCutoff = 0, labelLfcThresh = 0.3,
                        highlightGenes = NULL, labelTopN = NULL, pvCol = "FDR",
                        width = 9, height = 8, dpi = 600,
                        pointSize = 1.8,
                        baseFontSize = 16, titleFontSize = 18,
                        subtitleFontSize = 12, labelFontSize = 5,
                        labelSeed = 42,
                        legendFontSize = 13, showGrid = FALSE,
                        labelGenes = NULL,
                        upColor = "#D73027", downColor = "#4575B4",
                        nsColor = rgb(0,0,0,0.25), pointAlpha = 0.7,
                        hlineColor = "red", showVline = TRUE,
                        showTitle = TRUE, classicAxes = FALSE,
                        xLab = NULL, yLab = NULL, legendLabels = NULL,
                        legendOrder = c("up", "down", "ns"),
                        legendPosition = "top", labelFontFace = "plain") {
    if (grepl("ctrl", grp1, ignore.case = TRUE)) {
        tab$logFC <- -tab$logFC
        grp1 <- grp2
        grp2 <- "Ctrl"
    }
    upLabel <- paste0("Up in ", grp1)
    downLabel <- paste0("Down in ", grp1)
    pv <- tab[[pvCol]]
    if (is.null(yLab))
        yLab <- if (identical(pvCol, "FDR")) "-log10(FDR)" else paste0("-log10(", pvCol, ")")
    if (is.null(xLab)) xLab <- paste0("log2FC (", grp1, " vs ", grp2, ")")

    plotDf <- data.frame(gene=rownames(tab), logFC=tab$logFC, negLog10FDR = -log10(pv),
        status=ifelse(pv < pvThreshold & tab$logFC >  log2fcCutoff, upLabel,
                 ifelse(pv < pvThreshold & tab$logFC < -log2fcCutoff, downLabel, "NS")),
        stringsAsFactors = FALSE)

    ## highlightGenes ALWAYS get a label (regardless of labelLfcThresh) --
    ## they're the whole point of passing this argument. Otherwise, when
    ## labelTopN is set, label only the top labelTopN significant features
    ## BY pvCol (smallest first) in EACH direction -- caps total label
    ## count regardless of how many points are significant (labelLfcThresh
    ## alone can't do this: it labels EVERY significant point past a
    ## |logFC| bar, which gets illegible once there are dozens of hits).
    ## Otherwise, the original labelLfcThresh-gated rule.
    labelGenes <- if (!is.null(labelGenes)) {
        labelGenes
    } else if (!is.null(highlightGenes)) {
        highlightGenes
    } else if (!is.null(labelTopN)) {
        upIdx <- which(pv < pvThreshold & tab$logFC >  log2fcCutoff)
        downIdx <- which(pv < pvThreshold & tab$logFC < -log2fcCutoff)
        c(rownames(tab)[upIdx][order(pv[upIdx])][seq_len(min(labelTopN, length(upIdx)))],
          rownames(tab)[downIdx][order(pv[downIdx])][seq_len(min(labelTopN, length(downIdx)))])
    } else {
        rownames(tab)[pv < pvThreshold & abs(tab$logFC) > labelLfcThresh]
    }
    plotDf$label <- ifelse(plotDf$gene %in% labelGenes, plotDf$gene, NA)

    nUp <- sum(pv < pvThreshold & tab$logFC >  log2fcCutoff)
    nDown <- sum(pv < pvThreshold & tab$logFC < -log2fcCutoff)

    keyBreaks <- c(up = upLabel, down = downLabel, ns = "NS")
    keyLabels <- if (!is.null(legendLabels)) legendLabels[c("up", "down", "ns")] else
        c(up = paste0(upLabel, " (n=", nUp, ")"),
          down = paste0(downLabel, " (n=", nDown, ")"), ns = "Not significant")
    names(keyLabels) <- c("up", "down", "ns")

    pp1 <- ggplot(plotDf, aes(x = logFC, y = negLog10FDR, color = status)) +
        geom_point(size = pointSize, alpha = pointAlpha) +
        ## highlightGenes: a black ring drawn ON TOP of the normal Up/Down/
        ## NS point (color unchanged -- direction stays readable), not a
        ## new legend category -- keeps the existing Up/Down/NS legend
        ## intact. show.legend=FALSE so this layer doesn't add its own key.
        { if (!is.null(highlightGenes))
              geom_point(data = plotDf[plotDf$gene %in% highlightGenes, , drop = FALSE],
                         shape = 21, color = "black", fill = NA,
                         size = pointSize * 2.2, stroke = 0.9, show.legend = FALSE) } +
        geom_hline(yintercept = -log10(pvThreshold),
                   linetype = "dashed", color = hlineColor, linewidth = 0.6) +
        { if (showVline) geom_vline(xintercept = 0, color = "grey50", linewidth = 0.4) } +
        ggrepel::geom_text_repel(aes(label = label), size = labelFontSize, color = "black",
            fontface = labelFontFace,
            max.overlaps = 30, box.padding = 0.4,
            segment.color = "grey50", segment.size = 0.3,
            na.rm = TRUE, direction = "both",
            ## Shiva, 2026-12-10: same label placement on every run. A fixed
            ## seed, and a time limit high enough that max.iter (10000 steps)
            ## always ends the search (the default 0.5 s depends on CPU load).
            seed = labelSeed, max.time = 60) +
        scale_color_manual(name = NULL,
            breaks = unname(keyBreaks[legendOrder]),
            values = setNames(c(upColor, downColor, nsColor),
                              c(upLabel, downLabel, "NS")),
            labels = unname(keyLabels[legendOrder])) +
        labs(title = if (showTitle) paste0("Volcano: ", grp1, " vs ", grp2, upDownSuffix),
            subtitle = if (showTitle) subtitleText,
            x = xLab, y = yLab) +
        { if (classicAxes) theme_classic(base_size = baseFontSize)
          else theme_bw(base_size = baseFontSize) } +
        theme(plot.title = element_text(face = "bold", size = titleFontSize),
            plot.subtitle = element_text(size = subtitleFontSize, color = "grey40"),
            axis.title = element_text(size = baseFontSize),
            axis.text = element_text(size = baseFontSize - 2),
            legend.position = legendPosition,
            legend.text = element_text(size = legendFontSize),
            panel.grid = if (showGrid) ggplot2::element_line() else ggplot2::element_blank())

    ## Shiva, 2026-12-10: ggplot2 caches text descent per device type and
    ## font but not per resolution, so a plot saved earlier in the session at
    ## another dpi shifts this panel by a pixel and moves the labels. Empty
    ## that cache so the figure is the same whatever ran before it.
    descentCache <- get0("descent_cache", envir=asNamespace("ggplot2"), inherits=FALSE)
    if (is.environment(descentCache))
        rm(list=ls(descentCache, all.names=TRUE), envir=descentCache)
    ggsave(outFile, plot=pp1, width = width, height = height, dpi = dpi)
}
