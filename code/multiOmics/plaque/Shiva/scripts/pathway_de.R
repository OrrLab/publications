## Shiva wrote this script to perform pathway analysis (ORA + GSEA).
## Sources: Hannah's external DE files, and per-normalization DE CSVs from de_proteome.R.
## Significance filter: raw p-value < pvThreshold (not adjusted).
## 2026-06-11


## Timing:
starTime <- Sys.time()
print("The pathway analysis started at:")
print(starTime)

pvThreshold  <- taskParams$pvThreshold
deFolder     <- taskParams$deFolder
normDeDir    <- taskParams$normDeDir   ## relative to experimentPath, e.g. "deProteom/batch=SlideName/confounding=BrainRegion"
databases    <- taskParams$databases
minGSSize    <- taskParams$minGSSize
maxGSSize    <- taskParams$maxGSSize
topNEnrichplot <- taskParams$topNEnrichplot
## Reporting cutoff passed straight to runPathwayAnalysis(pCutoff=), which
## clusterProfiler/ReactomePA use as pvalueCutoff on GSEA/ORA results before
## they're ever written to results.csv. Default 0.05 (only significant terms
## kept) unless overridden in the experiment yaml; set to 1 to keep every
## tested term.
gseaPvalueCutoff <- taskParams$gseaPvalueCutoff
if (is.null(gseaPvalueCutoff)) gseaPvalueCutoff <- 0.05

## Legacy mode (Shiva, 2026-12-09): the non-pipeline branches below serve experiments
## from before 2026-12 and read files not shipped with the paper; the paper's
## experiment (2026-12-08_reproduce_Sun, run by reproduce_pipeline.R) never uses them.
pipelineMode <- !is.null(taskParams$normSeFrom)
outDir <- if(pipelineMode) file.path(exCon$experimentPath, task, cohort) else
          file.path(experimentPath, tasks)
dir.create(outDir, recursive=TRUE, showWarnings=FALSE)
log_info("Output directory: {outDir}")

## ── Helpers
## buildHugoMap() now lives in runPathwayAnalysis.R (sourced via libraries.R).

## Read a performDEs-output CSV (protein-indexed limma topTable: logFC,
## AveExpr, t, P.Value, adj.P.Val, B) and flip logFC sign — CSVs are written
## with HC as reference (HCvsHP); flip so positive = up in HP (plaque).
## Rownames stay as protein names; HUGO-symbol mapping happens inside
## runPathwayAnalysis(idType="protein", hugoMap=...).
normCsvToStandard <- function(csvPath) {
    df <- read.csv(csvPath, row.names=1, check.names=FALSE)
    df <- df[!is.na(df$P.Value), ]
    df$logFC <- -df$logFC
    df
}

## ── 1. Hannah's DE files
## Legacy, switched off: pathway analysis of Hannah's external DE files (not
## part of the paper's experiment).
if(FALSE){
log_info("=== Block 1: Hannah DE files ===")
hannahDir <- file.path(exCon$datasetPath, deFolder)
hannahOutDir <- file.path(outDir, "Hannah")
dir.create(hannahOutDir, recursive=TRUE, showWarnings=FALSE)

deFiles <- list.files(hannahDir, pattern="\\.xlsx$", full.names=TRUE)
log_info("Found {length(deFiles)} Hannah DE files.")

for (fpath in deFiles) {
    label <- tools::file_path_sans_ext(basename(fpath))
    label <- gsub("[^A-Za-z0-9_-]", "_", label)
    log_info("Processing Hannah file: {label}")

    de <- tryCatch(readDeFile(fpath),
                   error=function(e){ log_info("Failed to read {label}: {e$message}"); NULL })
    if (is.null(de)) next

    runPathwayAnalysis(deTable=de, savePath=file.path(hannahOutDir, label),
                       contrastName=label, analysisType=c("GSEA", "ORA"),
                       databases=databases, species="human",
                       oraFdrThresh=pvThreshold, oraUseRawP=TRUE,
                       minGSSize=minGSSize, maxGSSize=maxGSSize, topN=topNEnrichplot,
                       pCutoff=gseaPvalueCutoff)
}
}

## ── 2. Normalization-method DE (from de_proteome.R CSVs) 
log_info("=== Block 2: Normalization DE files ===")

if (!is.null(normDeDir) && nchar(normDeDir) > 0) {
    baseDeDir <- file.path(experimentPath, normDeDir)

    ## Load normSe to build protein → HUGO symbol mapping from rowData
    normSePath <- if(pipelineMode)
                      file.path(exCon$experimentPath, taskParams$normSeFrom, cohort, "normSe.rds") else
                      file.path(exCon$datasetPath, "normalized", paramsCom[["assay"]], "normSe.rds")
    hugoMap <- NULL
    if (file.exists(normSePath)) {
        log_info("Loading normSe for HUGO symbol mapping: {normSePath}")
        normSe  <- readRDS(normSePath)
        hugoMap <- buildHugoMap(normSe)
        nMapped <- sum(sapply(hugoMap, length) > 0)
        log_info("HUGO symbol map built: {nMapped} / {length(hugoMap)} proteins have symbols")
    } else {
        log_info("normSe not found at {normSePath} — falling back to protein names")
    }

    normMethods <- list.dirs(baseDeDir, full.names=FALSE, recursive=FALSE)
    normMethods <- normMethods[nchar(normMethods) > 0]
    log_info("Normalization methods found: {paste(normMethods, collapse=', ')}")

    for (normMethod in normMethods) {
        normMethodDir <- file.path(baseDeDir, normMethod)
        normOutDir <- file.path(outDir, "NormMethods", normMethod)
        dir.create(normOutDir, recursive=TRUE, showWarnings=FALSE)
        log_info("--- Normalization: {normMethod} ---")

        ## Each comparison is a subfolder (Center, Ring1, Ring2)
        compDirs <- list.dirs(normMethodDir, full.names=FALSE, recursive=FALSE)
        compDirs <- compDirs[nchar(compDirs) > 0]
        log_info("  Comparisons: {paste(compDirs, collapse=', ')}")

        for (comp in compDirs) {
            compDir <- file.path(normMethodDir, comp)
            csvFiles <- list.files(compDir, pattern="\\.csv$", full.names=TRUE)
            if (length(csvFiles) == 0) next

            ## Merge all CSVs within the comparison (typically one per contrast)
            deList <- lapply(csvFiles, function(f) {
                tryCatch(normCsvToStandard(f),
                         error=function(e){ log_info("  Failed to read {basename(f)}: {e$message}"); NULL })
            })
            deList <- Filter(Negate(is.null), deList)
            if (length(deList) == 0) next

            deMerged <- do.call(rbind, deList)
            ## If multiple contrasts were merged, keep the most significant p per protein
            deMerged <- deMerged[order(deMerged$P.Value), ]
            deMerged <- deMerged[!duplicated(rownames(deMerged)), ]

            label <- paste0(normMethod, "_", comp)
            log_info("  [{label}] {nrow(deMerged)} proteins loaded")

            if (is.null(hugoMap)) {
                log_info("  [{label}] No HUGO map available — skipping pathway analysis.")
                next
            }
            runPathwayAnalysis(deTable=deMerged, savePath=file.path(normOutDir, label),
                               contrastName=label, analysisType=c("GSEA", "ORA"),
                               databases=databases, species="human",
                               idType="protein", hugoMap=hugoMap,
                               oraFdrThresh=pvThreshold, oraUseRawP=TRUE,
                               minGSSize=minGSSize, maxGSSize=maxGSSize, topN=topNEnrichplot,
                               pCutoff=gseaPvalueCutoff)
        }
    }
} else {
    log_info("normDeDir not set — skipping normalization DE pathway analysis.")
}

## ── 3. GO_BP GSEA comparison tables, one sheet per normalization method
## Wide format: one row per pathway (ID + Description), columns
## {Comparison}_pvalue / {Comparison}_p.adjust / {Comparison}_NES per
## comparison (Center/Ring1/Ring2), so pvalue/NES can be eyeballed across
## comparisons within a method, and across methods by switching sheets.
## Requires gseaPvalueCutoff to have been set to 1 (see yaml) so results.csv
## isn't already pre-filtered to significant terms only.
if ("GO_BP" %in% databases && !is.null(normDeDir) && nchar(normDeDir) > 0) {
    log_info("=== Block 3: GO_BP GSEA comparison tables across normalization methods ===")

    normMethodsOutDir <- file.path(outDir, "NormMethods")
    normMethods <- list.dirs(normMethodsOutDir, full.names=FALSE, recursive=FALSE)
    normMethods <- normMethods[nchar(normMethods) > 0]

    wbGoBp <- openxlsx::createWorkbook()

    for (normMethod in normMethods) {
        normMethodDir <- file.path(normMethodsOutDir, normMethod)
        compDirs <- list.dirs(normMethodDir, full.names=FALSE, recursive=FALSE)
        compDirs <- compDirs[nchar(compDirs) > 0]

        goBpTables <- list()
        for (label in compDirs) {
            comp <- sub(paste0("^", normMethod, "_"), "", label)
            csvPath <- file.path(normMethodDir, label, "GO_BP",
                                  paste0(label, "_GSEA_GO_BP_results.csv"))
            if (!file.exists(csvPath)) {
                log_info("  [{normMethod}/{comp}] No GO_BP GSEA results.csv found — skipping.")
                next
            }
            df <- read.csv(csvPath, stringsAsFactors=FALSE)
            df <- df[, c("ID", "Description", "setSize", "pvalue", "p.adjust", "NES")]
            colnames(df)[3:6] <- paste0(comp, "_", colnames(df)[3:6])
            goBpTables[[comp]] <- df
        }

        if (length(goBpTables) == 0) {
            log_info("  [{normMethod}] No GO_BP comparisons available — skipping table.")
            next
        }

        wideTable <- Reduce(function(x, y) merge(x, y, by=c("ID", "Description"), all=TRUE),
                            goBpTables)
        wideTable <- wideTable[order(wideTable$ID), ]
        log_info("  [{normMethod}] GO_BP wide table: {nrow(wideTable)} pathways x {length(goBpTables)} comparisons")

        openxlsx::addWorksheet(wbGoBp, normMethod)
        openxlsx::writeData(wbGoBp, normMethod, wideTable)
    }

    goBpXlsxPath <- file.path(outDir, "GO_BP_GSEA_allPathways_byNormMethod.xlsx")
    openxlsx::saveWorkbook(wbGoBp, goBpXlsxPath, overwrite=TRUE)
    log_info("GO_BP comparison workbook written: {goBpXlsxPath}")
}

## ── 4. NES-by-method dot plot for selected GO_BP terms (Figs 2I, 3G)
## 2026-12-08. One plot per comparison in taskParams$figComparisons; terms from
## taskParams$figTerms (the paper's list), else the figTopN terms per method
## with the smallest p.adjust (< 0.05), ties broken by pvalue then |NES|.
figComparisons <- unlist(taskParams$figComparisons)
if (pipelineMode && "GO_BP" %in% databases && length(figComparisons) > 0) {
    log_info("=== Block 4: NES-by-method plots ===")
    normMethodsOutDir <- file.path(outDir, "NormMethods")
    figMethods <- unlist(taskParams$figMethods)
    for (comp in figComparisons) {
        gsDat <- do.call(rbind, lapply(figMethods, function(nm) {
            f <- file.path(normMethodsOutDir, nm, paste0(nm, "_", comp), "GO_BP",
                           paste0(nm, "_", comp, "_GSEA_GO_BP_results.csv"))
            if (!file.exists(f)) return(NULL)
            d <- read.csv(f, stringsAsFactors=FALSE)
            data.frame(method=nm, Description=d$Description, NES=d$NES,
                       pvalue=d$pvalue, p.adjust=d$p.adjust)
        }))
        if (is.null(gsDat)) next
        figTerms <- unlist(taskParams$figTerms)
        if (is.null(figTerms)) {
            figTerms <- unique(unlist(lapply(figMethods, function(nm) {
                x <- gsDat[gsDat$method == nm & gsDat$p.adjust < 0.05, ]
                head(x$Description[order(x$p.adjust, x$pvalue, -abs(x$NES))],
                     taskParams$figTopN)
            })))
        }
        missingTerms <- setdiff(figTerms, gsDat$Description)
        if (length(missingTerms))
            log_warn("Block 4 [{comp}]: terms not tested: {paste(missingTerms, collapse='; ')}")
        plotDat <- gsDat[gsDat$Description %in% figTerms, ]
        write.csv(plotDat[order(plotDat$Description, plotDat$method), ],
                  file.path(outDir, paste0("GO_BP_NES_byMethod_", comp, ".csv")),
                  row.names=FALSE)
        plotDat$method <- factor(plotDat$method, levels=rev(figMethods))
        plotDat$Description <- factor(plotDat$Description,
                                      levels=sort(unique(plotDat$Description)))
        nesMax <- ceiling(max(abs(plotDat$NES)) * 2) / 2
        pNes <- ggplot(plotDat, aes(x=Description, y=method,
                                    size=-log10(p.adjust), colour=NES)) +
            geom_point() +
            scale_colour_gradient2(low="#2166ac", mid="white", high="#b2182b",
                                   midpoint=0, limits=c(-nesMax, nesMax),
                                   name=paste0(comp, "_NES")) +
            scale_size_continuous(range=c(1, 9), name="-log10(p.adjust)") +
            scale_x_discrete(labels=function(x) stringr::str_wrap(x, 22)) +
            labs(x=NULL, y=NULL) +
            theme_bw(base_size=11) +
            theme(panel.grid=element_blank(),
                  axis.text.x=element_text(angle=45, hjust=1))
        ggsave(file.path(outDir, paste0("GO_BP_NES_byMethod_", comp, ".png")),
               plot=pNes, width=3 + 0.55 * nlevels(plotDat$Description),
               height=4.5, dpi=500)
        log_info("Block 4 [{comp}]: {nlevels(plotDat$Description)} terms plotted")
    }
}

print("The pathway analysis took:")
print(Sys.time() - starTime)
beep(sound=2)
