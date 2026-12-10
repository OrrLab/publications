#' Normalize GeoMx protein data
#'
#' QC and normalization of GeoMx protein counts. Uses the IgG isotype
#' controls as background and housekeeping (HK) proteins as a technical
#' reference. Runs in this order, writing plots and CSV files to savePath:
#' \enumerate{
#'   \item IgG QC. For each IgG, the CV of log10(count + 1) is computed within
#'     each segment and averaged over segments; its minimum Spearman r with
#'     the mean log2 count of the other IgGs is taken over segments. An IgG is
#'     excluded if CV > iggCvThresh or min r < iggMinSegCor.
#'   \item AOI QC. An AOI is flagged if |RLE median| > rleMedThresh, if the
#'     z-score of log10 total signal (signal proteins only) <
#'     totalSigZThresh, or if the z-score of log10 IgG geomean > iggZThresh.
#'     Flagged AOIs are removed only if removeOutliers = TRUE.
#'   \item Protein detection filter. Per AOI, LOQ = geomean x geoSD^2 of the
#'     stable IgGs. A protein is kept if its raw count is above the LOQ in at
#'     least loqMinFrac of the AOIs, or if it is in retainProteins.
#'   \item Normalization of the kept proteins. Each method multiplies an AOI's
#'     counts by a scale factor, SF = geomean over AOIs of x / x of that AOI,
#'     where x is the AOI's stable-IgG geomean ("NegNorm"), its HK geomean
#'     ("HK"), or its AOISurfaceArea ("Area"). Diagnostics (RLE, PCA,
#'     IgG-HK concordance) compare the methods.
#' }
#'
#' @param protSe SummarizedExperiment of raw protein counts, proteins in rows
#'   and AOIs in columns. colData must have the columns Samples (= the column
#'   names), SlideName and segmentCol; AOISurfaceArea is needed for "Area"
#'   normalization and is used for area diagnostics when present.
#' @param assayName character. Assay of raw counts. Default "counts"; if it
#'   is not found the first assay is used, with a warning.
#' @param iggNames character vector or NULL. Rows of IgG isotype controls
#'   (e.g. c("Ms IgG1", "Ms IgG2a", "Rb IgG")). If NULL, all rows whose name
#'   contains "IgG" (case-insensitive). Whatever is given, every row whose name
#'   contains "igg" is also treated as a control, never as a signal protein
#'   (with a warning).
#' @param hkNames character vector, required. Rows of housekeeping proteins
#'   (e.g. c("GAPDH", "Histone H3", "S6")). Not auto-detected, because which
#'   proteins are stable depends on the tissue.
#' @param loqMinFrac numeric in [0, 1]. Minimum fraction of AOIs in which a
#'   protein must be above the LOQ to be kept. Default 0.1.
#' @param iggCvThresh numeric. IgGs with a mean within-segment CV above this
#'   are excluded from the background. Default 0.5.
#' @param iggMinSegCor numeric. IgGs whose Spearman r with the other IgGs is
#'   below this in any segment are excluded from the background. Default 0.3.
#' @param iggZThresh numeric. AOIs with a z-score of log10 IgG geomean above
#'   this are flagged as high background. Default 3.
#' @param rleMedThresh numeric. AOIs with |median RLE| (log2 counts minus
#'   each protein's median) above this are flagged. Default 1.
#' @param totalSigZThresh numeric. AOIs with a z-score of log10 total signal
#'   (all proteins except IgG and HK) below this are flagged. Default -2.5.
#' @param removeOutliers logical. Remove the flagged AOIs before
#'   normalization. Default FALSE: the flags are only recorded (qcFlag).
#' @param normMethods character vector, any of "NegNorm", "HK" and "Area".
#'   Default all three.
#' @param pcaColorCols character vector or NULL. colData columns used to
#'   colour the PCA plots; names not found are skipped with a warning.
#' @param segmentCol character. colData column of the segment (AOI type).
#'   Default "SegmentLabel". It is copied to colData column SegmentLabel.
#' @param segmentLevels character vector or NULL. Only AOIs of these segments
#'   are used, in this order. Default NULL: all segments.
#' @param brainRegionCols character vector or NULL. colData columns that are
#'   TRUE/FALSE (or yes/no, 1/0) for each brain region; combined into one
#'   colData column BrainRegion.
#' @param savePath character. Folder for the plots and CSV files (created if
#'   missing).
#' @param retainProteins character vector or NULL. Signal proteins kept even
#'   if they fail the detection filter (e.g. a pathology marker), with a
#'   warning.
#'
#' @return A SummarizedExperiment of the signal proteins that pass the
#'   detection filter (IgG and HK rows removed) and the AOIs kept, with:
#'   \describe{
#'     \item{assays}{those of protSe; countsFilt (raw counts) and log2counts
#'       (log2(count + 1)); s2b (count / the AOI's stable-IgG geomean, not
#'       rescaled); and for each method in normMethods its normalized counts
#'       and their log2(x + 1): NegNorm, log2NegNorm; hkNorm, log2hkNorm;
#'       areaNorm, log2areaNorm.}
#'     \item{colData}{that of protSe plus SegmentLabel, BrainRegion (if
#'       brainRegionCols), TotalSignal, iggGeoMean, iggZ, rleMed, totalSigZ,
#'       qcFlag, negNormSf, and hkSf and areaSf if those methods are run.}
#'     \item{metadata}{normDiagnostics: numbers of proteins and AOIs before
#'       and after, flagged AOIs, stable IgGs, the thresholds used, the RLE
#'       IQR benchmark and the IgG-HK concordance.}
#'   }
#'
#' @references
#'   Decalf et al. (2019) J Immunol. User perspective on GeoMx DSP.
#'   PMC9216425 — ERCC -> nuclei -> HK/IgG normalization recommendation.
#'   Hernandez et al. (2022) Front Oncol. PMC9277770 — IgG/HK QC protocol.
#'   Pang et al. (2022) PMC10155752 — SNR >= 3 threshold for protein.
#'
#' @export

normalizeGeoMxProtein <- function(protSe, assayName="counts", iggNames= NULL,
                                  hkNames,loqMinFrac=0.1, iggCvThresh=0.5,
                                  iggMinSegCor=0.3, iggZThresh=3,
                                  rleMedThresh=1, totalSigZThresh= -2.5, removeOutliers=FALSE,
                                  normMethods=c("NegNorm", "HK", "Area"), pcaColorCols=NULL,
                                  segmentCol="SegmentLabel", segmentLevels=NULL, 
                                  brainRegionCols=NULL, savePath, retainProteins=NULL) {
    
    dir.create(savePath, recursive = TRUE, showWarnings = FALSE)
    log_info("[normalizeGeoMxProtein] ── Starting protein normalization ──")
    log_info("[normalizeGeoMxProtein] savePath = {savePath}")

    stopifnot(is(protSe, "SummarizedExperiment"))
    if (missing(hkNames) || length(hkNames) == 0)
        stop("[normalizeGeoMxProtein] hkNames is required. Supply the names of ",
             "housekeeping protein rows (e.g. c('GAPDH','Histone H3','S6')). ",
             "These cannot be auto-detected because they are biology-dependent.")

    ## 0. Extract raw matrix 
    availAss <- assayNames(protSe)
    rawMat <- if (assayName %in% availAss) {
                  assay(protSe, assayName)
              } else {
                  log_warn("[normalizeGeoMxProtein] assayName '{assayName}' not found; ",
                           "using first assay: {availAss[1]}")
                  assay(protSe, availAss[1])
              }

    allRowNames <- rownames(rawMat)
    log_info("[normalizeGeoMxProtein] Total rows in SE: {nrow(rawMat)}")
    log_info("[normalizeGeoMxProtein] All row names: ",
             paste(allRowNames, collapse = ", "))

    ## 0a. Resolve IgG rows 
    ## Auto-detect if not supplied — but log every match for verification
    if (is.null(iggNames)) {
        iggNames <- allRowNames[grepl("IgG", allRowNames, ignore.case = TRUE)]
        if (length(iggNames) == 0)
            stop("[normalizeGeoMxProtein] No IgG rows auto-detected. ",
                 "Supply iggNames explicitly.")
        log_info("[normalizeGeoMxProtein] Auto-detected IgG rows: ",
                 paste(iggNames, collapse = ", "))
        log_info("[normalizeGeoMxProtein] VERIFY: confirm these are your ",
                 "isotype controls, not target antibodies with 'IgG' in name.")
    } else {
        missing_igg <- setdiff(iggNames, allRowNames)
        if (length(missing_igg) > 0)
            stop("[normalizeGeoMxProtein] iggNames not found in SE: ",
                 paste(missing_igg, collapse = ", "))
        log_info("[normalizeGeoMxProtein] User-supplied IgG rows: ",
                 paste(iggNames, collapse = ", "))
    }

    ## 0a-safety-net. Whatever iggNames ended up being (auto-detected OR
    ## user-supplied), catch any row matching "igg" that isn't already in
    ## it and add it too -- 2026-08-21, added because a caller's iggNames
    ## list had "Ms IgG2b" left out (a stray edit, not a deliberate
    ## reclassification), which let it flow through as an ordinary signal
    ## protein into every downstream DE task. Isotype controls have no
    ## biological target by construction, so none of them should ever be
    ## testable outcome rows regardless of what the caller passed in --
    ## checked against this project's actual panel: exactly the 5 known
    ## isotype rows (Hmr IgG/Rb IgG/Ms IgG1/Ms IgG2b/Rt IgG2a) match
    ## "igg" case-insensitively out of 684 raw rows, no false positives.
    strayIgg <- setdiff(allRowNames[grepl("igg", allRowNames, ignore.case=TRUE)], iggNames)
    if (length(strayIgg) > 0) {
        log_warn("[normalizeGeoMxProtein] iggNames was missing ", length(strayIgg),
                 " row(s) that match 'igg' by name -- adding them as control rows ",
                 "regardless of caller input: ", paste(strayIgg, collapse=", "))
        iggNames <- union(iggNames, strayIgg)
    }

    ##  0b. Resolve HK rows
    missing_hk <- setdiff(hkNames, allRowNames)
    if (length(missing_hk) > 0)
        stop("[normalizeGeoMxProtein] hkNames not found in SE: ",
             paste(missing_hk, collapse = ", "))
    log_info("[normalizeGeoMxProtein] Housekeeping proteins: ",
             paste(hkNames, collapse = ", "))

    ##  0c. Separate signal proteins from controls 
    controlRows <- union(iggNames, hkNames)
    signalRows <- setdiff(allRowNames, controlRows)
    if (length(signalRows) == 0)
        stop("[normalizeGeoMxProtein] No signal protein rows remain after ",
             "removing IgG and HK rows.")

    iggMat <- rawMat[iggNames,   , drop = FALSE]
    hkMat <- rawMat[hkNames,    , drop = FALSE]
    signalMat <- rawMat[signalRows, , drop = FALSE]
##browser()
    log_info("[normalizeGeoMxProtein] Signal proteins: {nrow(signalMat)} | ",
             "IgG controls: {nrow(iggMat)} | HK proteins: {nrow(hkMat)} | ",
             "AOIs: {ncol(signalMat)}")

    ## 0d. Metadata 
    meta <- as.data.frame(colData(protSe))
    stopifnot("Samples" %in% colnames(meta), "SlideName" %in% colnames(meta))
    if (!segmentCol %in% colnames(meta))
        stop("[normalizeGeoMxProtein] segmentCol '", segmentCol,
             "' not found. Available: ", paste(colnames(meta), collapse = ", "))

    meta$SegmentLabel <- factor(meta[[segmentCol]],
                                levels=unique(meta[[segmentCol]]))

     ## segmentLevels subsetting 
    ## If supplied, restrict the working AOI set to only these segment levels.
    ## AOIs outside segmentLevels are preserved in the full meta for final
    ## colData assembly but excluded from all QC, normalization, and plots.
    allLevels <- levels(meta$SegmentLabel)
    if (!is.null(segmentLevels)) {
        badLevels <- setdiff(segmentLevels, allLevels)
        if (length(badLevels) > 0)
            stop("[normalizeGeoMxProtein] segmentLevels not found in '", segmentCol,
                 "': ", paste(badLevels, collapse = ", "),
                 ". Available: ", paste(allLevels, collapse = ", "))
        log_info("[normalizeGeoMxProtein] segmentLevels filter: keeping {paste(segmentLevels, collapse=', ')} ",
                 "({length(segmentLevels)} of {length(allLevels)} levels)")
        keepSegAois <- meta$Samples[meta$SegmentLabel %in% segmentLevels]
        metaExcluded <- meta[!meta$Samples %in% keepSegAois, , drop = FALSE]
        meta <- meta[meta$Samples %in% keepSegAois, , drop = FALSE]
        meta$SegmentLabel <- droplevels(factor(meta$SegmentLabel,
                                               levels = segmentLevels))
        ## Subset all count matrices to matching AOIs
        signalMat <- signalMat[, keepSegAois, drop = FALSE]
        iggMat <- iggMat[, keepSegAois, drop = FALSE]
        hkMat <- hkMat[, keepSegAois, drop = FALSE]
        log_info("[normalizeGeoMxProtein] After segmentLevels filter: ",
                 "{ncol(signalMat)} AOIs retained, {nrow(metaExcluded)} excluded.")
    } else {
        metaExcluded <- NULL
        log_info("[normalizeGeoMxProtein] segmentLevels = NULL: using all ",
                 "{length(allLevels)} segment levels.")
    }

    ## BrainRegion derivation (optional)
    if (!is.null(brainRegionCols) && length(brainRegionCols) > 0) {
        regionMat <- as.data.frame(lapply(meta[, brainRegionCols, drop = FALSE], function(x) {
                x <- as.character(x)
                dplyr::case_when(tolower(x) %in% c("true","1","yes") ~ TRUE,
                    tolower(x) %in% c("false","0","no") ~ FALSE,
                    TRUE ~ NA)}))
        rownames(regionMat) <- rownames(meta)
        meta$BrainRegion <- apply(regionMat, 1, function(x) {
            hit <- names(x)[which(x %in% TRUE)]
            if (length(hit) == 1) hit
            else if (length(hit) == 0) NA_character_
            else paste(hit, collapse = ";")
        })
    } else if (!"BrainRegion" %in% colnames(meta)) {
        meta$BrainRegion <- "Unknown"
    }

    ## Color palettes
    segLevels <- levels(meta$SegmentLabel)
    nSeg <- length(segLevels)
    nSlides <- length(unique(meta$SlideName))
    canonicalColors <- c(pos="#D73027", neg="#4575B4", env="#F46D43", bar="#74ADD1")
    segColors <- if (all(segLevels %in% names(canonicalColors))) {
        canonicalColors[segLevels]
    } else {
        nP <- max(3, min(nSeg, 12))
        setNames(colorRampPalette(RColorBrewer::brewer.pal(nP,
            if (nSeg <= 8) "Set2" else "Paired"))(nSeg), segLevels)
    }
    annoColors <- list(SegmentLabel = segColors, SlideName= setNames(
            colorRampPalette(RColorBrewer::brewer.pal(
                min(nSlides, 8), "Set2"))(nSlides), unique(meta$SlideName)))

    ## ── BLOCK A: PRE-NORMALIZATION DIAGNOSTICS 
    log_info("[normalizeGeoMxProtein] === BLOCK A: Pre-normalization diagnostics ===")

    meta$TotalSignal <- colSums(signalMat)[meta$Samples]

    ## A1. Raw signal distribution by segment
    rawDf <- as.data.frame(t(log2(signalMat + 1))) %>%
        tibble::rownames_to_column("Samples") %>%
        tidyr::pivot_longer(-Samples, names_to = "Protein",
                            values_to = "log2Count") %>%
        dplyr::left_join(meta %>% dplyr::select(Samples, SegmentLabel,
                                                 SlideName), by = "Samples")

    pA1 <- ggplot(rawDf, aes(x = SegmentLabel, y=log2Count,
                              fill=SegmentLabel)) +
        geom_violin(alpha = 0.6, trim = TRUE) +
        geom_boxplot(width = 0.15, fill = "white",
                     alpha = 0.7, outlier.size = 0.3) +
        scale_fill_manual(values = segColors) +
        labs(title= "Raw log2(count+1) by segment — protein",
             subtitle = "Pre-filter; signal proteins only (IgG and HK excluded)",
             x = "Segment", y = "log2(count+1)") +
        theme_bw(base_size = 12) +
        theme(plot.title = element_text(face = "bold"),
              legend.position = "none")
    ggsave(file.path(savePath, "A1_rawDist_bySegment.png"),
           plot = pA1, width = 6, height = 5, dpi = 300)

    ## A2. Total signal vs area
    ## AOISurfaceArea can be constant (e.g. "Full ROI" segments that all
    ## cover the whole scan area) -- cor() on a zero-variance vector
    ## returns NA with a warning rather than erroring, so guard the
    ## downstream comparison instead of crashing on NA > 0.7.
    if (length(unique(meta$AOISurfaceArea)) < 2) {
        log_info("[normalizeGeoMxProtein] AOISurfaceArea is constant across AOIs -- ",
                 "skipping area diagnostics (A2).")
    } else {
        corArea <- suppressWarnings(cor(log10(meta$AOISurfaceArea),
                       log10(meta$TotalSignal),
                       use = "complete.obs", method = "spearman"))
        log_info("[normalizeGeoMxProtein] Spearman r (TotalSignal ~ Area): ",
                 round(corArea, 3))
        if (!is.na(corArea) && corArea > 0.7)
            log_warn("[normalizeGeoMxProtein] r > 0.7: total signal is ",
                     "strongly area-driven. Check whether IgG controls ",
                     "show the same pattern before choosing normalization.")

        pA2 <- ggplot(meta, aes(x = log10(AOISurfaceArea),
                                 y = log10(TotalSignal),
                                 color = SegmentLabel)) +
            geom_point(size = 2.2, alpha = 0.8) +
            geom_smooth(method = "lm", se = TRUE, color = "black",
                        linetype = "dashed", linewidth = 0.7) +
            scale_color_manual(values = segColors) +
            labs(title= "Total protein signal vs ROI area",
                 subtitle = glue("Spearman r = {round(corArea,3)}. ",
                                 "r > 0.7 means area drives signal"),
                 x = "log10(Surface Area)", y = "log10(Total Signal)") +
            theme_bw(base_size = 11) +
            theme(plot.title = element_text(face = "bold"))
        ggsave(file.path(savePath, "A2_totalSig_vs_area.png"),
               plot = pA2, width = 6, height = 5, dpi = 300)
    }
    log_info("[normalizeGeoMxProtein] Saved A1-A2")

    ## ── BLOCK B: IgG QC 
    ## IgG isotype controls have no human/mouse target.
    ## Their counts reflect non-specific antibody binding = background.
    ## Used to compute per-AOI background for NegNorm normalization.
    ## QC checks per NanoString GeoScript:
    ##   1. CV across AOIs — high CV = unstable background estimator
    ##   2. Concordance between IgGs (log2-ratio SD) — should be low
    ##   3. Correlation with area — expected to be moderate (tracks capture)
    log_info("[normalizeGeoMxProtein] === BLOCK B: IgG QC ===")
    ## B1. IgG CV by segment — grouped bar
    ## CV computed within each segment separately
    ## High CV in one segment = IgG unstable in that tissue context
    ## Unequal CV across segments = background behaves differently by segment
    iggCvSegDf <- do.call(rbind, lapply(segLevels, function(seg) {
        segAois <- meta$Samples[meta$SegmentLabel == seg]
        segAois <- intersect(segAois, colnames(iggMat))
        if (length(segAois) < 2) return(NULL)
        data.frame(IgG= rownames(iggMat), Segment = seg,
                   CV= apply(log10(iggMat[, segAois, drop = FALSE] + 1), 1,
                             function(x) sd(x, na.rm = TRUE) /
                                         mean(x, na.rm = TRUE)))}))
##browser()
    ## Global CV (across all AOIs) still used for exclusion decision
    iggCvDf <- iggCvSegDf %>% dplyr::group_by(IgG) %>%
        dplyr::summarise(CV=mean(CV, na.rm = TRUE), .groups = "drop") %>% dplyr::arrange(CV)

    highCvIgg  <- iggCvDf$IgG[iggCvDf$CV > iggCvThresh]
    stableIggs <- setdiff(iggNames, highCvIgg)

    if (length(highCvIgg) > 0)
        log_warn("[normalizeGeoMxProtein] High-CV IgGs (mean CV > {iggCvThresh}): ",
                 paste(highCvIgg, collapse = ", "),
                 " — excluded from geomean background")
    if (length(stableIggs) == 0)
        stop("[normalizeGeoMxProtein] All IgGs have CV > {iggCvThresh}. ",
             "Cannot compute reliable background.")
    log_info("[normalizeGeoMxProtein] Stable IgGs for NegNorm background: ",
             paste(stableIggs, collapse = ", "))

    pB1 <- ggplot(iggCvSegDf,aes(x = IgG, y = CV, fill = Segment)) +
        geom_col(position = "dodge", alpha = 0.85, width = 0.7) +
        geom_hline(yintercept = iggCvThresh, color = "red",
                   linetype = "dashed", linewidth = 0.7) +
        annotate("text", x= 0.6, y= iggCvThresh + max(iggCvSegDf$CV, na.rm = TRUE) * 0.03,
                 label = paste0("CV = ", iggCvThresh, " stability threshold"),
                 hjust = 0, size = 3, color = "red") +
        scale_fill_manual(values = segColors, name = "Segment") +
        scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
        labs(title= "CV of IgG controls by segment type",
             subtitle = paste0("High or unequal CV across segments \u2192 ",
                               "IgG background unstable in that tissue context.\n",
                               "Exclusion threshold (mean CV > ", iggCvThresh,
                               ") applied to mean CV across segments."),
             x = "IgG control", y = "CV (log10 space)") +
        theme_bw(base_size = 12) + theme(plot.title= element_text(face = "bold"),
                                         plot.subtitle = element_text(size = 8.5, color = "grey30"),
                                         legend.position = "right")
    ggsave(file.path(savePath, "B1_igg_CV_bySegment.png"),
           plot = pB1, width = max(6, length(iggNames) * 1.5),
           height = 5, dpi = 300)



    ## B2. IgG concordance heatmap (log2-ratio SD between IgGs)
    ## Low SD = IgGs agree = reliable background anchor
    if (length(iggNames) > 1) {
        makeCorrPairsPlot(plotMat=iggMat, meta=meta, segmentCol=segmentCol,
                          segColors=segColors, savePath=savePath,
                          fileName="B2_igg_correlation_pairs_bySegment.png",
                          mainTitle="IgG control correlation by segment")

        iggLog2_all <- log2(iggMat + 1)

        minSegCorVec <- sapply(iggNames, function(ig) {
            others <- setdiff(iggNames, ig)
            otherGeom  <- colMeans(iggLog2_all[others, , drop = FALSE])
            segCors <- sapply(segLevels, function(seg) {
                idx <- meta$Samples[meta$SegmentLabel == seg]
                idx <- intersect(idx, colnames(iggMat))
                if (length(idx) < 3) return(NA_real_)
                suppressWarnings(cor(iggLog2_all[ig, idx], otherGeom[idx],
                                     method="spearman", use="complete.obs"))
            })
            min(segCors, na.rm = TRUE)
        })

        iggStabilityDf <- data.frame(IgG= iggNames, CV= iggCvDf$CV[match(iggNames, iggCvDf$IgG)],
                                     minSegCor= round(minSegCorVec, 3),
                                     failCV=iggCvDf$CV[match(iggNames, iggCvDf$IgG)] > iggCvThresh,
                                     failMinCor= minSegCorVec < iggMinSegCor, stringsAsFactors = FALSE) %>%
            dplyr::mutate(exclude=failCV | failMinCor,
                          reason= dplyr::case_when(failCV & failMinCor ~ "high CV + low segment cor",
                                                     failCV ~ paste0("CV=", round(CV, 3)),
                                                     failMinCor ~ paste0("min seg r=", round(minSegCor,
                                                                3)),TRUE ~ "pass"))

        log_info("[normalizeGeoMxProtein] IgG stability:")
        print(iggStabilityDf[, c("IgG", "CV", "minSegCor", "exclude", "reason")])

        excludedIggs <- iggStabilityDf$IgG[iggStabilityDf$exclude]
        stableIggs <- iggStabilityDf$IgG[!iggStabilityDf$exclude]

        if (length(excludedIggs) > 0)
            log_warn("[normalizeGeoMxProtein] Excluded IgGs: ",
                     paste(sprintf("%s (%s)", excludedIggs,
                                   iggStabilityDf$reason[iggStabilityDf$exclude]),
                           collapse = ", "))

        if (length(stableIggs) == 0)
            stop("[normalizeGeoMxProtein] All IgGs failed. Check thresholds.")
        log_info("[normalizeGeoMxProtein] Stable IgGs: ",
                 paste(stableIggs, collapse = ", "))
        iggStableMat <- iggMat[stableIggs, , drop = FALSE]
        
    }

    ## B3. IgG-area correlation — if r > 0.7, IgG tracks area
    ## (skip if AOISurfaceArea is constant -- correlation is undefined)
    if ("AOISurfaceArea" %in% colnames(meta) && length(unique(meta$AOISurfaceArea)) > 1) {
        iggAreaCor <- suppressWarnings(apply(iggMat, 1, function(x)
            cor(log10(x + 1),
                log10(meta$AOISurfaceArea[match(colnames(iggMat),
                                                meta$Samples)]),
                method = "spearman", use = "complete.obs")))
        log_info("[normalizeGeoMxProtein] IgG-area Spearman r ",
                 "(>0.7 = IgG tracks area not just background):")
        print(round(iggAreaCor, 3))
        if (any(iggAreaCor > 0.7, na.rm=TRUE))
            log_warn("[normalizeGeoMxProtein] IgG(s) with r > 0.7 to area: ",
                     paste(names(iggAreaCor)[which(iggAreaCor > 0.7)], collapse=", "),
                     ". IgG normalization will partially correct for area — ",
                     "this is expected but interpret NegNorm results carefully.")
    }

    ## B4. Per-AOI IgG geomean and Z-score
    iggStableMat <- iggMat[stableIggs, , drop = FALSE]
    logIgg <- log(iggStableMat + 1)
    iggGeoMean <- exp(colMeans(logIgg, na.rm = TRUE)) - 1
    iggZscore <- scale(log10(iggGeoMean + 1))[, 1]
    names(iggGeoMean) <- names(iggZscore) <- colnames(iggStableMat)

    meta$iggGeoMean <- iggGeoMean[meta$Samples]
    meta$iggZ <- iggZscore[meta$Samples]

    highBgAois <- meta$Samples[meta$iggZ > iggZThresh]
    log_info("[normalizeGeoMxProtein] High-background AOIs (iggZ > {iggZThresh}): ",
             length(highBgAois))
    if (length(highBgAois) > 0)
        log_info("[normalizeGeoMxProtein]   ", paste(highBgAois, collapse=", "))

    pB4 <- ggplot(data.frame(Samples=meta$Samples, IgGGeoMean=meta$iggGeoMean,
                   IgGZ=meta$iggZ, SegmentLabel=meta$SegmentLabel,
                   SlideName=meta$SlideName),
        aes(x=SegmentLabel, y=log10(IgGGeoMean+1), fill=SegmentLabel)) +
        geom_violin(alpha=0.6, trim=TRUE) +
        geom_boxplot(width=0.15, fill="white", alpha=0.8, outlier.size=0.4) +
        scale_fill_manual(values = segColors) +
        labs(title= "IgG geomean by segment",
             subtitle= "Segment differences = background varies by tissue context",
             x="Segment", y="log10(IgG geomean + 1)") + theme_bw(base_size=11) +
        theme(plot.title=element_text(face="bold"), legend.position="none")
    ggsave(file.path(savePath, "B4_igg_bySegment.png"),
           plot = pB4, width = 6, height = 5, dpi = 300)
    log_info("[normalizeGeoMxProtein] Saved B1-B4 IgG QC plots")

    ## ── BLOCK C: HOUSEKEEPING QC 
    ## HK proteins should be stable across AOIs regardless of biology.
    ## Key checks: CV, concordance with IgGs, slide effects.
    ## If a HK protein shows segment-specific expression, it is not a
    ## valid normalizer for that comparison.
    log_info("[normalizeGeoMxProtein] === BLOCK C: Housekeeping QC ===")

    hkCvDf <- data.frame(HK = rownames(hkMat),
        CV = apply(log2(hkMat + 1), 1, function(x)
                   sd(x, na.rm=TRUE) / mean(x, na.rm=TRUE)),
        MeanCount = rowMeans(hkMat)) %>% dplyr::arrange(CV)

    log_info("[normalizeGeoMxProtein] HK protein CV (log2 space):")
    print(hkCvDf)

    ## Area correlation for each HK — high r = HK tracks area = biased normalizer
    ## (skip if AOISurfaceArea is constant -- correlation is undefined)
    if ("AOISurfaceArea" %in% colnames(meta) && length(unique(meta$AOISurfaceArea)) > 1) {
        hkAreaCor <- suppressWarnings(apply(hkMat, 1, function(x)
            cor(log10(x + 1),
                log10(meta$AOISurfaceArea[match(colnames(hkMat),
                                                meta$Samples)]),
                method = "spearman", use = "complete.obs")))
        log_info("[normalizeGeoMxProtein] HK-area Spearman r:")
        print(round(hkAreaCor, 3))
        if (any(hkAreaCor > 0.7, na.rm=TRUE))
            log_warn("[normalizeGeoMxProtein] HK(s) with r > 0.7 to area: ",
                     paste(names(hkAreaCor)[which(hkAreaCor > 0.7)], collapse=", "),
                     ". These HKs track area — HK normalization will behave ",
                     "similarly to area normalization for this dataset.")
    }

    ## HK vs IgG concordance — if they agree, both are valid normalizers
    ## Compute per-AOI geomeans for comparison
    iggSfRaw <- iggGeoMean / mean(iggGeoMean)  ## preliminary, for concordance
    hkGeoMean <- exp(colMeans(log(hkMat + 1), na.rm=TRUE)) - 1
    hkSfRaw <- hkGeoMean / mean(hkGeoMean)
    if (length(hkNames) > 1) {
    makeCorrPairsPlot(plotMat=hkMat, meta=meta, segmentCol=segmentCol, segColors=segColors,
        savePath=savePath, fileName="C0_hk_correlation_pairs_bySegment.png",
        mainTitle = "Housekeeping protein correlation by segment")
}
    
    hkIggCor <- cor(log2(iggSfRaw), log2(hkSfRaw), method="spearman")
    log_info("[normalizeGeoMxProtein] IgG vs HK scale factor Spearman r = ",
             round(hkIggCor, 3),
             " (>0.8 = good concordance, either normalizer is valid)")
    if (hkIggCor < 0.6)
        log_warn("[normalizeGeoMxProtein] IgG and HK scale factors disagree ",
                 "(r < 0.6). This suggests background and technical loading ",
                 "are driven by different sources. Report both normalizations ",
                 "and interpret differences carefully.")

    ## C2. HK CV by segment — grouped bar
    ## Same logic as B1: CV computed within each segment
    ## Segment-specific high CV = HK is not a stable normalizer
    ## for comparisons involving that segment
    hkCvSegDf <- do.call(rbind, lapply(segLevels, function(seg) {
        segAois <- meta$Samples[meta$SegmentLabel == seg]
        segAois <- intersect(segAois, colnames(hkMat))
        if (length(segAois) < 2) return(NULL)
        data.frame(HK= rownames(hkMat),
                   Segment = seg, CV= apply(log10(hkMat[, segAois, drop = FALSE] + 1), 1,
                                            function(x) sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)))
    }))

    ## Global CV still used for the summary table
    hkCvDf <- hkCvSegDf %>% dplyr::group_by(HK) %>%
        dplyr::summarise(CV= mean(CV, na.rm = TRUE), MeanCount = NA_real_,
                         .groups= "drop") %>% dplyr::arrange(CV)

log_info("[normalizeGeoMxProtein] HK protein CV (mean across segments):")
print(hkCvDf %>% dplyr::select(HK, CV))

pC2 <- ggplot(hkCvSegDf, aes(x = HK, y = CV, fill = Segment)) +
    geom_col(position = "dodge", alpha = 0.85, width = 0.7) +
    geom_hline(yintercept = 0.15, color = "red",
               linetype = "dashed", linewidth = 0.7) +
    annotate("text", x= 0.6, y= 0.15 + max(hkCvSegDf$CV, na.rm = TRUE) * 0.03,
             label = "CV = 0.15 stability threshold",
             hjust = 0, size = 3, color = "red") +
    scale_fill_manual(values = segColors, name = "Segment") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title="CV of designated HK proteins by segment type",
         subtitle = paste0("High or unequal CV across segments \u2192 ",
             "HK normalisation unreliable.\n",
             "A protein with high CV in one segment should be excluded ",
             "from HK geomean for comparisons involving that segment."),
         x = "HK protein", y = "CV (log10 space)") + theme_bw(base_size=12) +
    theme(plot.title=element_text(face = "bold"),
          plot.subtitle = element_text(size = 8.5, color = "grey30"),
          legend.position = "right")
ggsave(file.path(savePath, "C2_hk_CV_bySegment.png"), plot=pC2, width=max(6,
    length(hkNames) * 1.5), height=5, dpi=300)

    pC1 <- ggplot(data.frame(IgGSF=iggSfRaw, HKSF=hkSfRaw,
                   Segment=meta$SegmentLabel[match(names(iggSfRaw),
                                                   meta$Samples)]),
        aes(x=log2(IgGSF), y=log2(HKSF), color=Segment)) +
        geom_point(size=2.2, alpha=0.8) +
        geom_abline(slope=1, intercept=0, linetype="dashed", color="red", linewidth=0.6) +
        geom_smooth(method="lm", se=FALSE, color="black",
                    linewidth=0.6, linetype="dotted") +
        scale_color_manual(values=segColors) +
        labs(title= "IgG vs HK scale factor concordance",
             subtitle = glue("Spearman r = {round(hkIggCor,3)}. ",
                             "Points on red line = perfect agreement. ",
                             "Divergence = background and loading are ",
                             "driven by different sources."), x="log2(IgG scale factor)",
             y = "log2(HK scale factor)") +
        theme_bw(base_size=11) +
        theme(plot.title=element_text(face="bold"))
    ggsave(file.path(savePath, "C1_igg_vs_hk_concordance.png"),
           plot=pC1, width=6, height=5, dpi=300)

 
    log_info("[normalizeGeoMxProtein] Saved C1-C2 HK QC plots")

    ## BLOCK D: AOI QUALITY FILTER
    log_info("[normalizeGeoMxProtein] === BLOCK D: AOI quality filter ===")

    rawLog2Sig <- log2(signalMat + 1)
    rowMedRaw <- apply(rawLog2Sig, 1, median, na.rm=TRUE)
    rleMedVec <- apply(sweep(rawLog2Sig, 1, rowMedRaw, "-"), 2,
                          median, na.rm=TRUE)
    names(rleMedVec) <- colnames(signalMat)

    logTotalSig  <- log10(meta$TotalSignal)
    names(logTotalSig) <- meta$Samples
    zScoreTotSig <- scale(logTotalSig)[, 1]
    names(zScoreTotSig) <- meta$Samples

    rleFail <- names(rleMedVec)[abs(rleMedVec) > rleMedThresh]
    zFail <- names(zScoreTotSig)[zScoreTotSig < totalSigZThresh]
    iggBgFail  <- meta$Samples[meta$iggZ > iggZThresh]
    failAois <- union(union(rleFail, zFail), iggBgFail)

    log_info("[normalizeGeoMxProtein] AOIs failing RLE: ", length(rleFail))
    log_info("[normalizeGeoMxProtein] AOIs failing total signal Z: ",
             length(zFail))
    log_info("[normalizeGeoMxProtein] AOIs failing IgG Z: ", length(iggBgFail))
    log_info("[normalizeGeoMxProtein] Total flagged: ", length(failAois))

    meta$rleMed <- rleMedVec[meta$Samples]
    meta$totalSigZ <- zScoreTotSig[meta$Samples]
    meta$qcFlag    <- meta$Samples %in% failAois

    qcDf <- data.frame(Samples= meta$Samples, SlideName= meta$SlideName,
        SegmentLabel=meta$SegmentLabel,
        log10TotalSig=round(logTotalSig[meta$Samples], 3),
        ZScore= round(zScoreTotSig[meta$Samples], 3),
        RLEmedian= round(rleMedVec[meta$Samples], 3),
        IgGZ= round(meta$iggZ, 3), FailRLE= meta$Samples %in% rleFail,
        FailZ= meta$Samples %in% zFail, FailIgG= meta$Samples %in% iggBgFail,
        Remove= meta$Samples %in% failAois) %>% dplyr::arrange(desc(Remove), RLEmedian)

    write.csv(qcDf, file.path(savePath, "D_aoi_qc_table.csv"), row.names=FALSE)

    pD <- ggplot(qcDf, aes(x=ZScore, y=RLEmedian,
                            color=SegmentLabel, shape=Remove)) +
        geom_point(size=2.4, alpha=0.85) +
        ggrepel::geom_text_repel(data=dplyr::filter(qcDf, Remove),
            aes(label=Samples), size=2.5,
            show.legend=FALSE, max.overlaps=20,
            seed=42, max.time=60) +   ## Shiva, 2026-12-10: same label placement on every run (fixed seed; max.iter, not CPU time, ends the search)
        geom_hline(yintercept=c(-rleMedThresh, rleMedThresh),
                   linetype="dashed", color="red", linewidth=0.6) +
        geom_vline(xintercept=totalSigZThresh,
                   linetype="dashed", color="red", linewidth=0.6) +
        scale_color_manual(values=segColors) +
        scale_shape_manual(values=c("FALSE"=16,"TRUE"=4),
                           labels=c("Pass","Fail"), name="QC status") +
        labs(title= "AOI quality filter — protein",
             subtitle = paste0(length(failAois), " AOIs flagged",
                 if (removeOutliers) " and removed." else " (removeOutliers=FALSE)."),
             x="Total signal Z-score (log10)", y="RLE median") +
        theme_bw(base_size=11) +
        theme(plot.title=element_text(face="bold"))
    ggsave(file.path(savePath, "D_aoi_qc_scatter.png"),
           plot=pD, width=8, height=6, dpi=300)

    if (removeOutliers && length(failAois) > 0) {
        keepAois <- setdiff(colnames(signalMat), failAois)
        signalMat <- signalMat[, keepAois, drop=FALSE]
        hkMat <- hkMat[, keepAois, drop=FALSE]
        iggMat <- iggMat[, keepAois, drop=FALSE]
        iggStableMat <- iggStableMat[, keepAois, drop=FALSE]
        iggGeoMean <- iggGeoMean[keepAois]
        meta <- meta[meta$Samples %in% keepAois, ]
        log_info("[normalizeGeoMxProtein] Removed {length(failAois)} AOIs. ",
                 "Keeping {ncol(signalMat)}.")
    }
    meta$TotalSignal <- colSums(signalMat)[meta$Samples]
 
    ## ── BLOCK E: NegNorm AND S2B
    ## Recompute IgG geomean on final AOI set
  
    log_info("[normalizeGeoMxProtein] === BLOCK E: NegNorm and S2B ===")
    logIggFinal <- log(iggStableMat + 1)
    iggGeoMeanFinal <- apply(iggStableMat, 2, function(x)
        pmax(exp(mean(log(pmax(x, 1e-3)))), 1))
    iggGeoSdFinal <- exp(apply(log(pmax(iggStableMat, 1e-3)), 2, sd, na.rm=TRUE))
    names(iggGeoMeanFinal) <- colnames(iggStableMat)
    ## Per-AOI LOQ: geomean × geoSD²
    loqProtein <- iggGeoMeanFinal * (iggGeoSdFinal ^ 2)
    log_info("[normalizeGeoMxProtein] IgG LOQ (per AOI) — ",
             "min: ", round(min(loqProtein), 2), ", median: ", round(median(loqProtein), 2),
             ", max: ", round(max(loqProtein), 2))
       ## S2B (Signal-to-Background)
    ## Formula: raw count / per-AOI IgG geomean (no rescaling).
    ## Equivalent to what orrLab call "S2B normalization" and what
    ## GeomxTools normalize(norm_method="neg") produces internally.
    ## Each protein's value is expressed as a multiple of local background.
    ## AOIs are NOT on a common scale.
    
    s2bMat <- sweep(signalMat, 2, iggGeoMeanFinal, "/")
    if (any(s2bMat < 0, na.rm = TRUE)) {
    stop("[normalizeGeoMxProtein] S2B matrix contains negative values — ",
         "raw counts appear to be negative. Check signalMat integrity.")
}

    ## Formula: raw count × (mean(iggGeoMean) / per-AOI iggGeoMean).
    ## Equivalent to NanoString GeoScript negative normalization.
    ##meanIggFinal <- mean(iggGeoMeanFinal)
    globalIgg <- exp(mean(log(iggGeoMeanFinal), na.rm = TRUE))
    negNormSf <- globalIgg / iggGeoMeanFinal
    negNorm <- sweep(signalMat, 2, negNormSf, "*")
    meta$negNormSf <- negNormSf[meta$Samples]

    log_info("[normalizeGeoMxProtein] S2B (unscaled) range: [",
             round(min(s2bMat), 2), ", ", round(max(s2bMat), 2), "]")
    log_info("[normalizeGeoMxProtein] Proteins with median S2B < 1 ",
             "(at or below background): ",
             sum(apply(s2bMat, 1, median, na.rm = TRUE) < 1))
    log_info("[normalizeGeoMxProtein] NegNorm scale factor range: [",
             round(min(negNormSf), 3), ", ", round(max(negNormSf), 3), "]")

    loqProtDf <- data.frame(Samples=names(loqProtein), LOQ=loqProtein,
        IgGGeoMean=iggGeoMeanFinal, IgGGeoSd=iggGeoSdFinal) %>%
        dplyr::left_join(meta %>% dplyr::select(Samples, SegmentLabel, SlideName),
                         by = "Samples")
        pE0a <- ggplot(loqProtDf, aes(x = SegmentLabel, y = log2(LOQ + 1),
                                   fill = SegmentLabel)) +
        geom_violin(alpha = 0.6, trim = TRUE) +
        geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.size = 0.3) +
        scale_fill_manual(values = segColors) +
        labs(title= "Per-AOI IgG LOQ by segment",
             subtitle = paste0("LOQ = IgG geomean × IgG geoSD². ",
                               "Segment differences = background is biology-dependent. ",
                               "A fixed global NegNorm threshold will be biased."),
             x = "Segment", y = "log2(LOQ + 1)") + theme_bw(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), legend.position = "none")
    ggsave(file.path(savePath, "E0a_loq_bySegment.png"),
           plot = pE0a, width = 6, height = 5, dpi = 300)
    

    ## ── BLOCK F: PROTEIN DETECTION FILTER 
    ## Keep a protein if its raw count exceeds IgG geomean × snrThresh in at least loqMinFrac fraction of AOIs.
    log_info("[normalizeGeoMxProtein] === BLOCK F: Protein detection filter ===")

   loqAligned  <- loqProtein[colnames(signalMat)] 
    detectedMat <- sweep(signalMat, 2, loqAligned, ">") 
    protDetRate <- rowMeans(detectedMat, na.rm=TRUE)
    passLOQ <- protDetRate >= loqMinFrac
    # retainProteins override — force-pass biologically critical proteins
    ## regardless of LOQ detection rate.
    forcedRetain <- character(0)
    if (!is.null(retainProteins) && length(retainProteins) > 0) {
        notFound <- setdiff(retainProteins, rownames(signalMat))
        if (length(notFound) > 0)
            log_warn("[normalizeGeoMxProtein] retainProteins not found in signal ",
                     "rows (already a control row, or misspelled?): ",
                     paste(notFound, collapse = ", "))
        forcedRetain <- intersect(retainProteins, rownames(signalMat))
        wouldDrop    <- intersect(forcedRetain, rownames(signalMat)[!passLOQ])
        if (length(wouldDrop) > 0) {
            log_warn("[normalizeGeoMxProtein] retainProteins OVERRIDE: ",
                     "{length(wouldDrop)} protein(s) forced through LOQ filter: ",
                     paste(wouldDrop, collapse = ", "))
            log_warn("[normalizeGeoMxProtein] Their detection rates: ",
                     paste(sprintf("%s=%.1f%%", wouldDrop,
                                   protDetRate[wouldDrop] * 100), collapse = ", "))
        }
        ## Apply override — set passLOQ to TRUE for all found retainProteins
        passLOQ[forcedRetain] <- TRUE
    }

    log_info("[normalizeGeoMxProtein] Filter: count > LOQ (geomean × geoSD²) ",
             "in >= {loqMinFrac * 100}% of AOIs")
    log_info("[normalizeGeoMxProtein]   Retained: {sum(passLOQ)} / {nrow(signalMat)} ",
             "({round(sum(passLOQ) / nrow(signalMat) * 100, 1)}%)")
    nForcedActual <- length(intersect(forcedRetain,
                                      rownames(signalMat)[protDetRate < loqMinFrac]))
    if (nForcedActual > 0)
        log_info("[normalizeGeoMxProtein]   Of which {nForcedActual} forced via retainProteins")
    failedProteins <- rownames(signalMat)[!passLOQ]
    log_info("[normalizeGeoMxProtein]   Removed:  {length(failedProteins)} proteins")
     ## Per-segment detection rates — critical for auditing segment-restricted proteins
    segDetRates <- do.call(rbind, lapply(segLevels, function(seg) {
        segAois <- intersect(meta$Samples[meta$SegmentLabel == seg],
                             colnames(detectedMat))
        if (length(segAois) == 0) return(NULL)
        rates <- rowMeans(detectedMat[, segAois, drop = FALSE], na.rm = TRUE)
        data.frame(Protein = names(rates), Segment = seg, DetRate = rates,
                   row.names = NULL)
    })) %>% tidyr::pivot_wider(names_from = Segment, values_from = DetRate)


    ## F1. LOQ threshold comparison across loqMinFrac values
    ## Mirrors RNA C1a — makes threshold choice explicit and auditable
    loqThresholds <- c(0.01, 0.05, 0.10, 0.15, 0.20)
    loqThreshDf <- lapply(loqThresholds, function(thr) {
        nPass <- sum(protDetRate >= thr)
        nFail <- nrow(signalMat) - nPass
        data.frame(Threshold =factor(paste0(thr * 100, "%"),
                               levels = paste0(loqThresholds * 100, "%")),
            Status= c("Retained", "Removed"), nProteins = c(nPass, nFail),
            Pct= c(round(nPass / nrow(signalMat) * 100, 1),
                          round(nFail / nrow(signalMat) * 100, 1)))}) %>% dplyr::bind_rows()

    retainedLabelsF <- loqThreshDf %>% dplyr::filter(Status == "Retained") %>%
        dplyr::mutate(Label = paste0(nProteins, "\n(", Pct, "%)"))
    pF1 <- ggplot(loqThreshDf, aes(x = Threshold, y = nProteins, fill = Status)) +
        geom_col(position = "stack", alpha = 0.85, width = 0.6) +
        geom_text(data = retainedLabelsF, aes(label = Label, y = nProteins / 2),
                  color = "white", fontface = "bold", size = 3.5) +
        geom_vline(xintercept = which(loqThresholds == loqMinFrac),
                   linetype = "dashed", color = "black", linewidth = 0.8) +
        scale_fill_manual(values = c(Retained = "#4575B4", Removed = "#D73027")) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
        labs(title    = "Proteins retained at each LOQ detection threshold",
             subtitle = glue("Total proteins: {nrow(signalMat)}. ",
                             "Detection = count > IgG geomean × geoSD² per AOI. ",
                             "Dashed = selected threshold ({loqMinFrac * 100}%)."),
             x = "Min fraction of AOIs above LOQ", y = "Number of proteins",
             fill = NULL) +
        theme_bw(base_size = 12) +
        theme(plot.title = element_text(face = "bold"), legend.position = "top")
    ggsave(file.path(savePath, "F1_loq_threshold_comparison.png"),
           plot = pF1, width = 6, height = 5, dpi = 300)

    ## F2. Per-protein detection rate — ranked, coloured by pass/fail
    detRankDf <- data.frame(Protein  = rownames(signalMat), DetRate=protDetRate,
        PassLOQ= passLOQ) %>% dplyr::arrange(DetRate) %>%
        dplyr::mutate(Protein = factor(Protein, levels = Protein))

    pF2 <- ggplot(detRankDf, aes(x = Protein, y = DetRate, fill = PassLOQ)) +
        geom_col(alpha = 0.85) + geom_hline(yintercept=loqMinFrac, color="red",
                   linetype="dashed", linewidth = 0.7) +
        scale_fill_manual(values = c("TRUE" = "#4575B4", "FALSE" = "#D73027"),
                          labels = c("TRUE" = "Pass LOQ", "FALSE" = "Fail LOQ"),
                          name = NULL) + labs(title= "Per-protein LOQ detection rate — ranked",
             subtitle = glue("Fraction of AOIs where count > LOQ. ",
                             "Red = {loqMinFrac * 100}% threshold."),
             x="Protein", y="Fraction of AOIs above LOQ") + theme_bw(base_size = 10) +
        theme(plot.title=element_text(face = "bold"),
              axis.text.x=element_text(angle = 45, hjust=1, size = 7))
    ggsave(file.path(savePath, "F2_loq_detRate_perProtein.png"),
           plot = pF2, width = 8, height = 5, dpi = 300)

    ## Save the list of proteins removed by the LOQ detection filter, with
    ## overall + per-segment detection rates, for audit purposes.
    removedProteinsDf <- data.frame(Protein = failedProteins,
                                    DetectionRate = protDetRate[failedProteins],
                                    LoqMinFrac = rep(loqMinFrac, length(failedProteins)),
                                    row.names = NULL) %>%
        dplyr::left_join(segDetRates, by = "Protein") %>%
        dplyr::arrange(DetectionRate)
    openxlsx::write.xlsx(removedProteinsDf,
                         file.path(savePath, "F_removed_proteins.xlsx"))
    log_info("[normalizeGeoMxProtein] Saved removed-protein list to ",
             "F_removed_proteins.xlsx ({length(failedProteins)} proteins)")

    signalFilt <- signalMat[passLOQ, , drop = FALSE]
    s2bFilt <- s2bMat[passLOQ,    , drop = FALSE]   ## unscaled, field S2B
    negNormFilt <- negNorm[passLOQ,   , drop = FALSE]   ## rescaled, DE-ready



    ##  BLOCK G: HK NORMALIZATION 
    log_info("[normalizeGeoMxProtein] === BLOCK G: Computing normalizations ===")
    normList <- list()
    sfList <- list()

   
    ## Always include NegNorm normalization in normList for benchmark
    if ("NegNorm" %in% normMethods) {
        normList[["NegNorm"]] <- negNormFilt
        sfList[["NegNorm"]] <- negNormSf
        log_info("[normalizeGeoMxProtein] NegNorm normalization included")
    }

    ## G2. Housekeeping normalization
    ## Divide each AOI by geomean of stable HK proteins
    ## This corrects for technical loading differences
    ## Add this line at the top of Block G, before hkGeoMeanFinal computation:
    hkMat <- hkMat[, colnames(signalFilt), drop = FALSE]
    if ("HK" %in% normMethods) {
       hkGeoMeanFinal <- exp(colMeans(log(hkMat), na.rm = TRUE))
###meanHk  <- mean(hkGeoMeanFinal)
        globalHk <- exp(mean(log(hkGeoMeanFinal), na.rm = TRUE))
        hkSf <- globalHk / hkGeoMeanFinal
        ##hkSf <- meanHk / hkGeoMeanFinal
        hkNorm  <- sweep(signalFilt, 2, hkSf, "*")
        normList[["HK"]] <- hkNorm
        sfList[["HK"]] <- hkSf
        meta$hkSf <- hkSf[meta$Samples]
        log_info("[normalizeGeoMxProtein] HK SF range: [",
                 round(min(hkSf),3), ", ", round(max(hkSf),3), "]")
    }

    if ("Area" %in% normMethods) {
        if (!"AOISurfaceArea" %in% colnames(meta))
            stop("[normalizeGeoMxProtein] 'Area' normalization requires AOISurfaceArea ",
                 "in colData. Column not found.")
        areaVec <- setNames(meta$AOISurfaceArea, meta$Samples)
        areaVec <- areaVec[colnames(signalFilt)]
        globalArea <- exp(mean(log(areaVec), na.rm = TRUE))
        areaSf <- globalArea / areaVec
        areaNorm <- sweep(signalFilt, 2, areaSf, "*")
        normList[["Area"]] <- areaNorm
        sfList[["Area"]] <- areaSf
        meta$areaSf <- areaSf[meta$Samples]
        log_info("[normalizeGeoMxProtein] Area SF range: [",
                 round(min(areaSf), 3), ", ", round(max(areaSf), 3), "]")
    }

         
    ## ── BLOCK H: SAVE NORMALIZATION FACTORS
    log_info("[normalizeGeoMxProtein] === BLOCK H: Saving normalization factors ===")

    ## S2B factor = 1/iggGeoMeanFinal (multiplicative equivalent of dividing by IgG geomean)
    sfCsvList <- list(S2B = setNames(1 / iggGeoMeanFinal, colnames(signalFilt)))
    for(nm in names(sfList)) sfCsvList[[nm]] <- sfList[[nm]]

    sfCsvDf <- data.frame(
        Samples = colnames(signalFilt),
        do.call(cbind, lapply(sfCsvList, function(sf) sf[colnames(signalFilt)]))
    )
    colnames(sfCsvDf)[-1] <- paste0("SF_", names(sfCsvList))
    write.csv(sfCsvDf, file.path(savePath, "normalization_factors.csv"), row.names=FALSE)
    log_info("[normalizeGeoMxProtein] Normalization factors saved to normalization_factors.csv")

    ## ── BLOCK I: POST-NORMALIZATION RLE + PCA
    log_info("[normalizeGeoMxProtein] === BLOCK I: Post-normalization RLE + PCA ===")

    metaIndexed <- meta
    rownames(metaIndexed) <- meta$Samples

    logMatList <- c(list(Raw=log2(signalFilt + 1), S2B=log2(s2bFilt),
        NegNorm=log2(negNormFilt)), 
        setNames(lapply(names(normList),
                        function(nm) log2(normList[[nm]] + 1)),
                 names(normList)))
    resolvedPcaCols <- if (!is.null(pcaColorCols) && length(pcaColorCols) > 0) {
        available <- colnames(metaIndexed)
        bad <- setdiff(pcaColorCols, available)
        if (length(bad) > 0)
            log_warn("[normalizeGeoMxProtein] pcaColorCols not found in colData, skipping: ",
                     paste(bad, collapse = ", "))
        intersect(pcaColorCols, available)
    } else {
        "SegmentLabel"
    }
    ## Always include SegmentLabel (needed for shape, and as a baseline view)
    resolvedPcaCols <- unique(c("SegmentLabel", resolvedPcaCols))
    log_info("[normalizeGeoMxProtein] PCA color columns: ",
             paste(resolvedPcaCols, collapse = ", "))
    ## Build a color palette for each resolved column once
    .makePcaColors <- function(col, df) {
        vals <- sort(unique(na.omit(df[[col]])))
        n    <- length(vals)
        if (col == "SegmentLabel") {
            ## use canonical segment colors where possible
            canonical <- c(pos="#D73027", neg="#4575B4", env="#F46D43", bar="#74ADD1")
            if (all(vals %in% names(canonical))) return(canonical[vals])
        }
        pal <- if (n <= 8)  RColorBrewer::brewer.pal(max(3, n), "Set2")
               else if (n <= 12) RColorBrewer::brewer.pal(12, "Paired")
               else grDevices::rainbow(n)
        setNames(colorRampPalette(pal)(n), vals)
    }
    pcaColorPalettes <- setNames(
        lapply(resolvedPcaCols, .makePcaColors, df = metaIndexed),
        resolvedPcaCols)

    ## Shape scale: SegmentLabel levels mapped to filled shapes
    shapeValues <- setNames(c(16, 17, 15, 18, 8, 3, 4, 1)[seq_along(segLevels)],
        segLevels)

    rleIqrVec <- numeric(0L)
    ## Order AOIs by group (then slide) so each SegmentLabel forms a
    ## contiguous colored band below -- left in original/arbitrary column
    ## order, the fill color is scattered pixel-to-pixel and unreadable
    ## once there are more than a couple hundred AOIs.
    sampleOrder <- metaIndexed$Samples[order(metaIndexed$SegmentLabel, metaIndexed$SlideName)]
    ##browser()
    for (nm in names(logMatList)) {
        logN   <- logMatList[[nm]]
        rowMed <- apply(logN, 1, median, na.rm = TRUE)
        rleVal <- sweep(logN, 1, rowMed, "-")

        ## S2B excluded from the RLE IQR benchmark (not a proper normalization)
        if (nm != "S2B") {
            rleIqrVec[nm] <- median(apply(rleVal, 2, IQR, na.rm = TRUE))
        }

        rleDf <- as.data.frame(rleVal) %>%
            tibble::rownames_to_column("Protein") %>%
            tidyr::pivot_longer(-Protein, names_to = "Samples", values_to = "RLE") %>%
            dplyr::left_join(metaIndexed %>%
                                 dplyr::select(Samples, SegmentLabel, SlideName),
                             by = "Samples")
        rleDf$Samples <- factor(rleDf$Samples, levels = sampleOrder)

        ## With hundreds-to-thousands of AOIs, each box is only a few
        ## pixels wide -- two things bury the fill color at that width:
        ## (1) outlier points (one per protein beyond the whiskers, across
        ## every AOI) overplot solid black on top of everything, and (2)
        ## geom_boxplot's default black outline stroke is wide enough
        ## relative to a ~3px box to cover the entire box itself, so no
        ## fill is ever visible regardless of color. Drop outliers (the
        ## box/whisker range already carries the per-AOI spread this plot
        ## is meant to show) and the outline (colour=NA -- fill is the
        ## only thing that needs to render here); the ordering above is
        ## what makes the surviving fill color read as contiguous group
        ## blocks instead of single-pixel noise.
        pRle <- ggplot(rleDf, aes(x = Samples, y = RLE, fill = SegmentLabel)) +
            geom_boxplot(outlier.shape = NA, colour = NA) +
            geom_hline(yintercept = 0, color = "red",
                       linetype = "dashed", linewidth = 0.5) +
            scale_fill_manual(values = segColors) +
            labs(title = paste("RLE —", nm), x = NULL,
                 y = "Relative Log Expression") + theme_bw(base_size = 9) +
            theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  plot.title = element_text(face = "bold"))
        ggsave(file.path(savePath, paste0("I_rle_", nm, ".png")),
               plot = pRle, width = 10, height = 4, dpi = 300)


        if (ncol(logN) >= 3 && nrow(logN) >= 3) {
            varPerProt <- apply(logN, 1, var, na.rm=TRUE)
            topIdx <- order(varPerProt,
                            decreasing=TRUE)[seq_len(min(100, nrow(logN)))]
            pca <- prcomp(t(logN[topIdx, ]), scale.=TRUE)
            varExp <- round(summary(pca)$importance[2, 1:2] * 100, 1)
            
            pcaSelectCols <- unique(c("Samples", "SegmentLabel", "qcFlag",
                                      resolvedPcaCols))
            pcaSelectCols <- intersect(pcaSelectCols, colnames(metaIndexed))

             pcaDf <- as.data.frame(pca$x[, 1:2]) %>%
                tibble::rownames_to_column("Samples") %>%
                dplyr::left_join(
                    metaIndexed %>% dplyr::select(dplyr::all_of(pcaSelectCols)),
                    by = "Samples")

            ## One plot per color column
            for (colorCol in resolvedPcaCols) {
                colPal <- pcaColorPalettes[[colorCol]]

                ## factorize so ggplot respects palette names
                plotDf <- pcaDf
                plotDf[[colorCol]] <- factor(plotDf[[colorCol]],
                                             levels = names(colPal))

                subtitle_txt <- if (colorCol == "SegmentLabel") {
                    "Color = Segment type  |  Shape = Segment type"
                } else {
                    paste0("Color = ", colorCol, "  |  Shape = Segment type")
                }

                pPca <- ggplot(plotDf, aes(x=PC1, y=PC2,
                                           color=.data[[colorCol]],
                                           shape = SegmentLabel)) +
                    geom_point(size = 2.4, alpha= 0.85) +
                    scale_color_manual(values=colPal, na.value = "grey60",
                                       name=colorCol) +
                    scale_shape_manual(values=shapeValues,
                                       name="Segment") +
                    labs(title=paste("PCA —", nm),
                         subtitle = subtitle_txt,
                         x = paste0("PC1 (", varExp[1], "%)"),
                         y = paste0("PC2 (", varExp[2], "%)")) +
                    theme_bw(base_size=11) +
                    theme(plot.title= element_text(face = "bold"),
                          plot.subtitle = element_text(size = 9, color = "grey30"))
            
          
            ## filename: I_pca_<method>_<colorCol>.png
                fname <- paste0("I_pca_", nm, "_", colorCol, ".png")
                ggsave(file.path(savePath, fname),
                       plot = pPca, width = 6, height = 5, dpi = 300)
            }
        }
        log_info("[normalizeGeoMxProtein] Saved I RLE + PCA for: {nm}")
    }

    ##  BLOCK J: NORMALIZATION BENCHMARK 
    log_info("[normalizeGeoMxProtein] === BLOCK J: RLE IQR benchmark ===")

    rleIqrDf <- data.frame(Method=names(rleIqrVec),
                            RLE_IQR=as.numeric(rleIqrVec)) %>%
        dplyr::arrange(RLE_IQR) %>%
        dplyr::mutate(Method=factor(Method, levels=Method))

    pJ1 <- ggplot(rleIqrDf, aes(x=Method, y=RLE_IQR, fill=Method)) +
        geom_col(alpha=0.85) +
        geom_text(aes(label=round(RLE_IQR, 3)), vjust=-0.4, size=3.5) +
        scale_y_continuous(expand=expansion(mult=c(0, 0.12))) +
        labs(title    = "RLE IQR by normalization method — lower is better",
             subtitle = "Raw included as baseline. Primary method = lowest RLE IQR.",
             x=NULL, y="Median RLE IQR") +
        theme_bw(base_size=12) +
        theme(plot.title=element_text(face="bold"), legend.position="none")
    ggsave(file.path(savePath, "J1_rle_iqr_benchmark.png"),
           plot=pJ1, width=6, height=4, dpi=300)

    log_info("[normalizeGeoMxProtein] RLE IQR benchmark:")
    print(rleIqrDf)

    ## ── BLOCK K: ASSEMBLE OUTPUT SE
   log_info("[normalizeGeoMxProtein] === BLOCK K: Assembling output SE ===")
    seSignal <- protSe[signalRows, colnames(signalFilt)]
    seFilt <- seSignal[passLOQ, ]
    colData(seFilt) <- S4Vectors::DataFrame(meta[colnames(signalFilt), , drop = FALSE])

    ## Always present
    assay(seFilt, "countsFilt", withDimnames = FALSE) <- signalFilt
    assay(seFilt, "log2counts", withDimnames = FALSE) <- log2(signalFilt + 1)
    assay(seFilt, "s2b", withDimnames = FALSE) <- s2bFilt

    ## SNR normalization — rescaled IgG normalization, DE-ready.
    ## raw × (mean(iggGeoMean) / per-AOI iggGeoMean). Equivalent to
    ## NanoString GeoScript negative normalization. Use this for limma.
    if ("NegNorm" %in% normMethods) {
        assay(seFilt, "NegNorm", withDimnames = FALSE) <- negNormFilt
        assay(seFilt, "log2NegNorm", withDimnames = FALSE) <- log2(negNormFilt + 1)
    }

    if ("HK" %in% normMethods) {
        assay(seFilt, "hkNorm",     withDimnames=FALSE) <- normList[["HK"]]
        assay(seFilt, "log2hkNorm", withDimnames=FALSE) <- log2(normList[["HK"]] + 1)
    }

    if ("Area" %in% normMethods) {
        assay(seFilt, "areaNorm",     withDimnames=FALSE) <- normList[["Area"]]
        assay(seFilt, "log2areaNorm", withDimnames=FALSE) <- log2(normList[["Area"]] + 1)
    }
    
    
   metadata(seFilt)$normDiagnostics <- list(nProteinsRaw=nrow(signalMat),
        nProteinsAfterNegNorm = nrow(signalFilt), nAoisRaw= ncol(signalMat),
        nAoisFlagged= length(failAois), nAoisFinal= ncol(signalFilt), flaggedAois=failAois,
        stableIggs=stableIggs, hkNames=hkNames,
        loqMinFrac=loqMinFrac, iggCvThresh= iggCvThresh,
        iggMinSegCor=iggMinSegCor, iggZThresh= iggZThresh,
        rleMedThresh= rleMedThresh, totalSigZThresh= totalSigZThresh,
        removeOutliers= removeOutliers, normMethods= normMethods,
        rleIqrBenchmark= rleIqrDf, negNormHkConcordance=hkIggCor,
        retainProteins=retainProteins)

    log_info("[normalizeGeoMxProtein] Output SE: {nrow(seFilt)} proteins x ",
             "{ncol(seFilt)} AOIs")
    log_info("[normalizeGeoMxProtein] Assays: ",
             paste(assayNames(seFilt), collapse=", "))
    log_info("[normalizeGeoMxProtein] ── Pipeline complete ──")


 

    return(seFilt)
}
