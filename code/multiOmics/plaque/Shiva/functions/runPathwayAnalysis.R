#' Pathway analysis: GSEA and/or ORA across GO, KEGG, Reactome
#'
#' Reads a DE result table (limma or edgeR output) and runs GSEA and/or ORA
#' across GO-BP, GO-MF, GO-CC, KEGG, and Reactome. Produces dotplots,
#' ridgeplots (GSEA only), enrichment maps, and per-database CSV results.
#'
#' Supports human and mouse. Handles limma and edgeR column naming
#' automatically. Rank metric is configurable.
#'
#' @param deTable data.frame. DE result table with gene symbols as rownames.
#'   Must contain a logFC column. P-value column is auto-detected:
#'   'adj.P.Val' (limma) or 'FDR' (edgeR). Can also supply a CSV file path.
#' @param savePath character. Output directory. Created if absent.
#' @param contrastName character. Label for file names and plot titles.
#'   e.g. "BigvsCtrl".
#' @param analysisType character vector. One or both of "GSEA" and "ORA".
#'   Default c("GSEA", "ORA").
#' @param databases character vector. Subset of
#'   c("GO_BP","GO_MF","GO_CC","KEGG","Reactome"). Default all five.
#' @param species character. "human" or "mouse". Default "human".
#' @param rankMetric character. How to compute GSEA rank. One of:
#'   "signed_p"  : sign(logFC) * -log10(pvalue)  [default, robust for small n]
#'   "logFC"     : logFC only [use when p-values are unreliable]
#'   "stat"      : t-statistic or F-statistic column directly
#'   "signed_fdr": sign(logFC) * -log10(FDR/adj.P.Val)
#' @param oraFdrThresh numeric. FDR threshold for defining the foreground
#'   gene list in ORA. Default 0.05.
#' @param oraLfcThresh numeric. |logFC| threshold for ORA foreground.
#'   Default 0. Set > 0 to add effect size filter.
#' @param oraDirection character. "up", "down", or "both". Which DE genes
#'   to use as ORA foreground. Default "both".
#' @param minGSSize integer. Minimum gene set size. Default 10.
#' @param maxGSSize integer. Maximum gene set size. Default 500.
#' @param pCutoff numeric. Adjusted p-value cutoff for reporting.
#'   Default 0.05. Set to 1 to return all terms.
#' @param topN integer. Number of terms shown in summary plots. Default 20.
#' @param customGeneSet data.frame or NULL. Optional custom gene set in
#'   TERM2GENE format (columns: term, gene as Entrez ID character).
#'   If provided, runs alongside the standard databases.
#' @param idType character. "symbol" (default, rownames are already HUGO
#'   gene symbols) or "protein" (rownames are protein names that must be
#'   mapped to HUGO symbols via hugoMap before any other step).
#' @param hugoMap named list or NULL. Required when idType="protein".
#'   protein name -> character vector of HUGO symbols. Build one with
#'   buildHugoMap(se). Rows mapping to multiple symbols are expanded
#'   (one row per symbol); rows with no mapping are dropped; if two
#'   proteins map to the same symbol, the more significant row (lowest
#'   FDR/adj.P.Val) is kept.
#' @param oraUseRawP logical. If TRUE, the ORA foreground (oraFdrThresh) is
#'   applied to the raw p-value column instead of FDR/adj.P.Val. Useful for
#'   underpowered proteomics contrasts where raw-p filtering is preferred.
#'   Default FALSE.
#' @param customForeground character vector or NULL. If supplied, ORA uses
#'   this EXACT gene list as its foreground (matched against gene SYMBOL --
#'   i.e. HUGO symbols when idType="protein", since the foreground is
#'   matched after protein->HUGO expansion) instead of deriving one from
#'   oraFdrThresh/oraLfcThresh/oraDirection filtering on deTable (those 3
#'   are ignored when this is set). Background is unchanged -- still every
#'   gene/protein in deTable. Use this for a gene list that ISN'T itself an
#'   FDR-filterable subset of deTable's own contrast -- e.g. a Venn-diagram
#'   region computed by comparing multiple separate DE results. GSEA (if
#'   also requested via analysisType) is unaffected -- it always ranks
#'   deTable's full gene list regardless of this parameter. Default NULL
#'   preserves the original FDR-filter-based foreground for every existing
#'   caller.
#' @param dpi resolution for all saved PNG plots. Default 300 (unchanged
#'   from the original behavior). Use e.g. 600 for publication-quality
#'   combination (color + text) figures.
#' @param axisTextSize point size for term/category axis labels
#'   (dotplot/ridgeplot/NES-barplot y axis). Default 8 (unchanged).
#' @param baseFontSize point size passed to ggplot2::theme_bw(base_size=)
#'   for the dotplot/ridgeplot/NES-barplot -- controls overall plot text
#'   (titles, legend, axis titles). NULL (default) keeps each plot's
#'   original base size (11 for dotplot/NES-barplot, 10 for ridgeplot).
#'
#' @return Named list of enrichment result objects, one per database per
#'   analysis type. Invisibly. All outputs also written to savePath.
#'
#' @details
#' Column auto-detection: if 'adj.P.Val' is present (limma), it is used as
#' the FDR column. If 'FDR' is present (edgeR), that is used. If both are
#' absent, the function stops with an informative error.
#'
#' ORA background: all genes present in deTable (i.e. all detected genes),
#' not the full genome. This is the correct background for spatial
#' transcriptomics and single-cell data where not all genes are detectable.
#'
#' @importFrom clusterProfiler gseGO gseKEGG enrichGO enrichKEGG bitr
#' @importFrom ReactomePA gsePathway enrichPathway
#' @importFrom enrichplot dotplot ridgeplot pairwise_termsim emapplot gseaplot2
#' @importFrom msigdbr msigdbr
#' @importFrom org.Hs.eg.db org.Hs.eg.db
#' @importFrom org.Mm.eg.db org.Mm.eg.db
#' @importFrom dplyr arrange distinct filter mutate
#' @importFrom logger log_info log_warn
#'
#' @export

runPathwayAnalysis <- function(deTable, savePath, contrastName,
                               analysisType  = c("GSEA", "ORA"),
                               databases= c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome"),
                               species= "human", rankMetric= "signed_p",
                               oraFdrThresh  = 0.05, oraLfcThresh  = 0, oraDirection  = "both",
                               minGSSize= 10, maxGSSize= 500, pCutoff=0.05, topN= 20,
                               customGeneSet = NULL,
                               idType = "symbol", hugoMap = NULL,
                               oraUseRawP = FALSE, customForeground = NULL,
                               dpi = 300, axisTextSize = 8, baseFontSize = NULL) {

    dir.create(savePath, recursive = TRUE, showWarnings = FALSE)

    ## Accept file path instead of data.frame
    if (is.character(deTable) && file.exists(deTable)) {
        log_info("[runPathwayAnalysis] Reading DE table from: ", deTable)
        deTable <- read.csv(deTable, row.names = 1, stringsAsFactors = FALSE)
    }
    stopifnot(is.data.frame(deTable))
    stopifnot("logFC" %in% colnames(deTable))

    ## Protein -> HUGO symbol mapping (one row per mapped symbol)
    if (idType == "protein") {
        if (is.null(hugoMap))
            stop("[runPathwayAnalysis] idType='protein' requires hugoMap ",
                 "(see buildHugoMap()).")
        nProt <- nrow(deTable)
        deTable <- .expandProteinsToSymbols(deTable, hugoMap)
        log_info("[runPathwayAnalysis] Protein -> HUGO symbol: ", nProt,
                 " proteins -> ", nrow(deTable), " gene-symbol rows")
    } else if (idType != "symbol") {
        stop("[runPathwayAnalysis] idType must be 'symbol' or 'protein'")
    }

    ## Auto-detect p-value and FDR columns
    ## limma: adj.P.Val, P.Value
    ## edgeR: FDR, PValue
    fdrCol <- if ("adj.P.Val" %in% colnames(deTable)) {
                  "adj.P.Val"
              } else if ("FDR" %in% colnames(deTable)) {
                  "FDR"
              } else {
                  stop("[runPathwayAnalysis] Cannot find FDR column. ",
                       "Expected 'adj.P.Val' (limma) or 'FDR' (edgeR). ",
                       "Available columns: ", paste(colnames(deTable), collapse = ", "))
              }

    pvalCol <- if ("P.Value" %in% colnames(deTable)) {
                   "P.Value"   ## limma
               } else if ("PValue" %in% colnames(deTable)) {
                   "PValue"    ## edgeR
               } else {
                   log_warn("[runPathwayAnalysis] No raw p-value column found. ",
                            "Falling back to FDR column for rank metric.")
                   fdrCol
               }

    statCol <- if ("t" %in% colnames(deTable)) {
                   "t"   ## limma t-statistic
               } else if ("F" %in% colnames(deTable)) {
                   "F"   ## edgeR F-statistic — note: unsigned, use with caution
               } else {
                   NULL
               }

    log_info("[runPathwayAnalysis] Detected columns — FDR: '", fdrCol,
             "', pval: '", pvalCol,
             "', stat: '", ifelse(is.null(statCol), "none", statCol), "'")
    log_info("[runPathwayAnalysis] Species: ", species,
             " | Databases: ", paste(databases, collapse = ", "),
             " | Analysis: ", paste(analysisType, collapse = ", "))

    ## Validate rankMetric
    validMetrics <- c("signed_p", "logFC", "stat", "signed_fdr")
    if (!rankMetric %in% validMetrics)
        stop("[runPathwayAnalysis] rankMetric must be one of: ",
             paste(validMetrics, collapse = ", "))
    if (rankMetric == "stat" && is.null(statCol))
        stop("[runPathwayAnalysis] rankMetric='stat' requested but no t/F ",
             "column found in deTable.")
    if (rankMetric == "stat" && statCol == "F")
        log_warn("[runPathwayAnalysis] F-statistic is unsigned — rank metric ",
                 "will not preserve direction. Consider 'signed_p' instead.")

    ## OrgDb selection
    orgDb <- switch(species,
                    human = org.Hs.eg.db::org.Hs.eg.db,
                    mouse = org.Mm.eg.db::org.Mm.eg.db,
                    stop("[runPathwayAnalysis] species must be 'human' or 'mouse'"))

    keggOrg <- switch(species, human = "hsa", mouse = "mmu")

    ##  1. Symbol → Entrez mapping 

    geneSymbols <- rownames(deTable)
    mapped <- clusterProfiler::bitr(geneSymbols, fromType = "SYMBOL", toType= "ENTREZID",
                                    OrgDb= orgDb, drop= TRUE)

    nMapped <- nrow(mapped)
    nTotal  <- length(geneSymbols)
    log_info("[runPathwayAnalysis] Mapped ", nMapped, "/", nTotal,
             " genes to Entrez IDs (",
             round(nMapped / nTotal * 100, 1), "%)")
    if (nMapped / nTotal < 0.7)
        log_warn("[runPathwayAnalysis] < 70% mapping rate. Check that gene ",
                 "symbols match the org.Xx.eg.db version and species.")
    ## Build Entrez → Symbol lookup for downstream annotation
    entrezToSym <- setNames(mapped$SYMBOL, mapped$ENTREZID)

    deMapped <- deTable %>%
        tibble::rownames_to_column("SYMBOL") %>%
        dplyr::inner_join(mapped, by = "SYMBOL") %>%
        dplyr::mutate(.fdr   = .data[[fdrCol]], .pval= .data[[pvalCol]],
                      .lfc   = logFC,
                      ## Compute rank metric — guard against log(0) with 1e-300
                      rankMetricVal = switch(rankMetric,
                                             signed_p= sign(logFC) * -log10(.data[[pvalCol]] + 1e-300),
                                             logFC= logFC, stat= .data[[statCol]],
                                             signed_fdr = sign(logFC) * -log10(.data[[fdrCol]] + 1e-300)))

    ##  2. GSEA ranked vector 
    ## One Entrez ID per symbol (keep highest absolute rank if multi-mapped)
    ## Sorted descending — required by clusterProfiler

    if ("GSEA" %in% analysisType) {
        rankedVec <- deMapped %>%
            dplyr::arrange(dplyr::desc(abs(rankMetricVal))) %>%
            dplyr::distinct(ENTREZID, .keep_all = TRUE) %>%
            dplyr::arrange(dplyr::desc(rankMetricVal)) %>%
            { setNames(.$rankMetricVal, .$ENTREZID) }

        log_info("[runPathwayAnalysis] GSEA rank metric: '", rankMetric,
                 "' | range: [", round(min(rankedVec), 2),
                 ", ", round(max(rankedVec), 2),
                 "] | n genes: ", length(rankedVec))
    }

    ##3. ORA gene lists

    if ("ORA" %in% analysisType) {
        if (!is.null(customForeground)) {
            ## Externally-supplied foreground (e.g. a curated/Venn-derived
            ## gene list that isn't itself an FDR-filterable subset of
            ## THIS deTable -- oraFdrThresh/oraLfcThresh/oraDirection are
            ## ignored in this branch). Matched against SYMBOL (post
            ## protein->HUGO expansion when idType="protein", so
            ## customForeground should be HUGO symbols either way).
            ## Background is unchanged -- still every gene/protein in
            ## deTable, same as the FDR-filtered path below.
            oraFg <- deMapped %>% dplyr::filter(SYMBOL %in% customForeground)
            log_info("[runPathwayAnalysis] ORA foreground: customForeground (",
                     length(customForeground), " gene(s) supplied, ", nrow(oraFg),
                     " matched in deTable) -- oraFdrThresh/oraLfcThresh/oraDirection ignored")
        } else {
            oraFilterCol <- if (oraUseRawP) ".pval" else ".fdr"
            oraFg <- deMapped %>%
                dplyr::filter(.data[[oraFilterCol]] < oraFdrThresh,
                              abs(.lfc) >= oraLfcThresh)

            if (oraDirection == "up") {
                oraFg <- dplyr::filter(oraFg, .lfc > 0)
            } else if (oraDirection == "down") {
                oraFg <- dplyr::filter(oraFg, .lfc < 0)
            }
            log_info("[runPathwayAnalysis] ORA foreground: ", nrow(oraFg),
                     " genes (FDR<", oraFdrThresh,
                     ", |logFC|>=", oraLfcThresh,
                     ", direction=", oraDirection, ")")
        }

        ## Background = all detected genes (not full genome)
        oraBg  <- deMapped$ENTREZID
        oraFgIds <- oraFg$ENTREZID

        log_info("[runPathwayAnalysis] ORA background: ",
                 length(oraBg), " detected genes")

        if (length(oraFgIds) < 5)
            log_warn("[runPathwayAnalysis] Very few ORA foreground genes (<5). ",
                     if (!is.null(customForeground)) "Check customForeground's symbol mapping."
                     else "Consider relaxing oraFdrThresh or oraLfcThresh.")
    }

    ## ── 4. Database loop

    allResults <- list()

    ## One workbook per analysis type, one sheet per database — written to
    ## savePath after the database loop below.
    wbGsea <- if ("GSEA" %in% analysisType) openxlsx::createWorkbook() else NULL
    wbOra  <- if ("ORA" %in% analysisType) openxlsx::createWorkbook() else NULL

    for (db in databases) {

        log_info("[runPathwayAnalysis] === Database: ", db, " ===")
        dbDir <- file.path(savePath, db)
        dir.create(dbDir, recursive = TRUE, showWarnings = FALSE)

        ## ── 4a. GSEA 

        if ("GSEA" %in% analysisType) {
            gseaRes <- tryCatch({
                switch(db, GO_BP = clusterProfiler::gseGO(geneList= rankedVec, OrgDb= orgDb,
                                                          ont= "BP", minGSSize= minGSSize, maxGSSize= maxGSSize,
                                                          pvalueCutoff = pCutoff, verbose= FALSE, seed= 42),
                       GO_MF = clusterProfiler::gseGO(geneList= rankedVec, OrgDb= orgDb,
                                                      ont= "MF", minGSSize= minGSSize, maxGSSize= maxGSSize,
                                                      pvalueCutoff = pCutoff, verbose= FALSE, seed= 42),
                       GO_CC = clusterProfiler::gseGO(geneList= rankedVec, OrgDb= orgDb,
                                                      ont= "CC", minGSSize= minGSSize, maxGSSize= maxGSSize,
                                                      pvalueCutoff = pCutoff, verbose= FALSE, seed= 42),
                       KEGG = clusterProfiler::gseKEGG(geneList= rankedVec,
                                                       organism= keggOrg, minGSSize= minGSSize,
                                                       maxGSSize= maxGSSize, pvalueCutoff = pCutoff,
                                                       verbose= FALSE, seed= 42),
                       Reactome = ReactomePA::gsePathway(geneList= rankedVec,
                                                         organism= species, minGSSize= minGSSize, maxGSSize= maxGSSize,
                                                         pvalueCutoff = pCutoff, verbose= FALSE, seed= 42))
            }, error = function(e) {
                log_warn("[runPathwayAnalysis] GSEA ", db,
                         " failed: ", e$message)
                NULL
            })

            gseaRes <- .addGeneSymbols(gseaRes, entrezToSym)
            allResults[[paste0("GSEA_", db)]] <- gseaRes
            .savePlots(gseaRes,
                       prefix   = paste0(contrastName, "_GSEA_", db),
                       outDir   = dbDir,
                       title    = paste0(contrastName, " | GSEA | ", db),
                       type     = "GSEA",
                       topN     = topN,
                       pCutoff  = pCutoff,
                       dpi      = dpi, axisTextSize = axisTextSize,
                       baseFontSize = baseFontSize)
            if (!is.null(gseaRes) && nrow(gseaRes@result) > 0) {
                openxlsx::addWorksheet(wbGsea, db)
                openxlsx::writeData(wbGsea, db, gseaRes@result)
            }
        }

        ## ── 4b. ORA 

        if ("ORA" %in% analysisType) {
            oraRes <- tryCatch({
                switch(db,
                       GO_BP = clusterProfiler::enrichGO(
                                                    gene          = oraFgIds,
                                                    universe      = oraBg,
                                                    OrgDb         = orgDb,
                                                    ont           = "BP",
                                                    minGSSize     = minGSSize,
                                                    maxGSSize     = maxGSSize,
                                                    pAdjustMethod = "BH",
                                                    pvalueCutoff  = pCutoff,
                                                    readable      = TRUE),
                       GO_MF = clusterProfiler::enrichGO(
                                                    gene          = oraFgIds,
                                                    universe      = oraBg,
                                                    OrgDb         = orgDb,
                                                    ont           = "MF",
                                                    minGSSize     = minGSSize,
                                                    maxGSSize     = maxGSSize,
                                                    pAdjustMethod = "BH",
                                                    pvalueCutoff  = pCutoff,
                                                    readable      = TRUE),
                       GO_CC = clusterProfiler::enrichGO(
                                                    gene          = oraFgIds,
                                                    universe      = oraBg,
                                                    OrgDb         = orgDb,
                                                    ont           = "CC",
                                                    minGSSize     = minGSSize,
                                                    maxGSSize     = maxGSSize,
                                                    pAdjustMethod = "BH",
                                                    pvalueCutoff  = pCutoff,
                                                    readable      = TRUE),
                       KEGG = clusterProfiler::enrichKEGG(
                                                   gene          = oraFgIds,
                                                   universe      = oraBg,
                                                   organism      = keggOrg,
                                                   minGSSize     = minGSSize,
                                                   maxGSSize     = maxGSSize,
                                                   pAdjustMethod = "BH",
                                                   pvalueCutoff  = pCutoff),
                       Reactome = ReactomePA::enrichPathway(
                                                  gene          = oraFgIds,
                                                  universe      = oraBg,
                                                  organism      = species,
                                                  minGSSize     = minGSSize,
                                                  maxGSSize     = maxGSSize,
                                                  pAdjustMethod = "BH",
                                                  pvalueCutoff  = pCutoff,
                                                  readable      = TRUE)
                       )
            }, error = function(e) {
                log_warn("[runPathwayAnalysis] ORA ", db,
                         " failed: ", e$message)
                NULL
            })

            oraRes <- .addGeneSymbols(oraRes, entrezToSym)
            allResults[[paste0("ORA_", db)]] <- oraRes
            .savePlots(oraRes, prefix   = paste0(contrastName, "_ORA_", db),
                       outDir   = dbDir,
                       title    = paste0(contrastName, " | ORA | ", db),
                       type     = "ORA",
                       topN     = topN,
                       pCutoff  = pCutoff,
                       dpi      = dpi, axisTextSize = axisTextSize,
                       baseFontSize = baseFontSize)
            if (!is.null(oraRes) && nrow(oraRes@result) > 0) {
                openxlsx::addWorksheet(wbOra, db)
                openxlsx::writeData(wbOra, db, oraRes@result)
            }
        }
    }

    ## Save the combined per-contrast workbooks (one sheet per database)
    if (!is.null(wbGsea) && length(names(wbGsea)) > 0) {
        gseaXlsxPath <- file.path(savePath, paste0(contrastName, "_GSEA.xlsx"))
        openxlsx::saveWorkbook(wbGsea, gseaXlsxPath, overwrite = TRUE)
        log_info("[runPathwayAnalysis] Saved GSEA results workbook: ", gseaXlsxPath)
    }
    if (!is.null(wbOra) && length(names(wbOra)) > 0) {
        oraXlsxPath <- file.path(savePath, paste0(contrastName, "_ORA.xlsx"))
        openxlsx::saveWorkbook(wbOra, oraXlsxPath, overwrite = TRUE)
        log_info("[runPathwayAnalysis] Saved ORA results workbook: ", oraXlsxPath)
    }

    ## ── 5. Custom gene set (GSEA only)

    if (!is.null(customGeneSet) && "GSEA" %in% analysisType) {
        log_info("[runPathwayAnalysis] Running custom gene set GSEA")
        stopifnot(all(c("term", "gene") %in% colnames(customGeneSet)))

        customRes <- tryCatch(clusterProfiler::GSEA(geneList= rankedVec,
                                                    TERM2GENE    = customGeneSet,
                                                    minGSSize    = minGSSize,
                                                    maxGSSize    = maxGSSize,
                                                    pvalueCutoff = pCutoff,
                                                    verbose      = FALSE,
                                                    seed         = 42),
                              error = function(e) {
                                  log_warn("[runPathwayAnalysis] Custom GSEA failed: ",
                                           e$message)
                                  NULL
                              })
        customRes <- .addGeneSymbols(customRes, entrezToSym)
        allResults[["GSEA_custom"]] <- customRes
        customDir <- file.path(savePath, "custom")
        dir.create(customDir, showWarnings = FALSE)
        .savePlots(customRes,
                   prefix  = paste0(contrastName, "_GSEA_custom"),
                   outDir  = customDir,
                   title   = paste0(contrastName, " | GSEA | custom"),
                   type    = "GSEA",
                   topN    = topN,
                   pCutoff = pCutoff,
                   dpi     = dpi, axisTextSize = axisTextSize,
                   baseFontSize = baseFontSize)
    }

    log_info("[runPathwayAnalysis] Complete. Results in: ", savePath)
    return(invisible(allResults))
}


## Build a protein-name -> HUGO symbol map from a SummarizedExperiment's
## rowData. Returns a named list: protein name -> character vector of gene
## symbols. Comma-separated HUGOSymbol cells are split into multiple symbols.
## Pass the result as the `hugoMap` argument to runPathwayAnalysis(idType="protein").
buildHugoMap <- function(se, hugoCol = "HUGOSymbol") {
    rd <- as.data.frame(SummarizedExperiment::rowData(se))
    if (!hugoCol %in% colnames(rd)) {
        log_warn("[buildHugoMap] '", hugoCol, "' column not found in rowData ",
                 "— returning NULL.")
        return(NULL)
    }
    setNames(
        lapply(rd[[hugoCol]], function(h) {
            if (is.na(h) || !nzchar(trimws(h))) return(character(0))
            trimws(strsplit(h, ",")[[1]])
        }),
        rownames(rd))
}

## Expand a protein-indexed deTable to one row per HUGO symbol using hugoMap.
## Proteins with no mapping are dropped. If multiple proteins map to the same
## symbol, keep the row with the lowest FDR/adj.P.Val (or P-value/PValue if
## no FDR column is present).
## Not exported. Called only by runPathwayAnalysis.
.expandProteinsToSymbols <- function(deTable, hugoMap) {
    proteins <- rownames(deTable)
    rows <- lapply(seq_along(proteins), function(i) {
        syms <- hugoMap[[proteins[i]]]
        if (is.null(syms) || length(syms) == 0) return(NULL)
        sub <- deTable[rep(i, length(syms)), , drop = FALSE]
        sub$.symbol <- syms
        rownames(sub) <- NULL
        sub
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows) == 0)
        stop("[runPathwayAnalysis] No proteins mapped to HUGO symbols via hugoMap.")
    ## 2026-12-08, Shiva: symbols are kept in a column, not in the row names.
    ## Before, rbind made duplicated row names unique by appending digits, so
    ## a second protein for e.g. MAPK1 became "MAPK12"/"MAPK13" -- real genes --
    ## and entered GSEA/ORA with the wrong protein's statistics.
    out <- do.call(rbind, rows)

    rankCol <- if ("adj.P.Val" %in% colnames(out)) {
                   "adj.P.Val"
               } else if ("FDR" %in% colnames(out)) {
                   "FDR"
               } else if ("P.Value" %in% colnames(out)) {
                   "P.Value"
               } else if ("PValue" %in% colnames(out)) {
                   "PValue"
               } else {
                   NULL
               }
    if (!is.null(rankCol)) {
        ## BH-adjusted values tie often; break ties with the raw p-value.
        pCol <- intersect(c("P.Value", "PValue"), colnames(out))
        out <- if (length(pCol)) out[order(out[[rankCol]], out[[pCol[1]]]), ] else
                   out[order(out[[rankCol]]), ]
    }
    out <- out[!duplicated(out$.symbol), , drop = FALSE]
    rownames(out) <- out$.symbol
    out$.symbol <- NULL
    out
}

## ── Internal plot helper
## Not exported. Called only by runPathwayAnalysis.
## Handles both GSEA and ORA result objects with shared plot logic.

.savePlots <- function(enrichObj, prefix, outDir, title,
                       type = "GSEA", topN = 20, pCutoff = 0.05,
                       dpi = 300, axisTextSize = 8, baseFontSize = NULL) {

    ## Per-plot base_size unchanged (11/10/11) unless the caller overrides.
    dotBaseSize   <- if (is.null(baseFontSize)) 11 else baseFontSize
    ridgeBaseSize <- if (is.null(baseFontSize)) 10 else baseFontSize
    nesBaseSize   <- if (is.null(baseFontSize)) 11 else baseFontSize

    ## enrichplot::ridgeplot()/dotplot() check inherits(showCategory,"numeric"),
    ## which is FALSE for an integer (e.g. topN read from YAML as 10L) and
    ## silently breaks ridgeplot's internal `selected` assignment. Force double.
    topN <- as.numeric(topN)

    if (is.null(enrichObj) || nrow(enrichObj@result) == 0) {
        log_info("[.savePlots] ", prefix, " — no results returned")
        return(invisible(NULL))
    }

    nSig <- sum(enrichObj@result$p.adjust < pCutoff, na.rm = TRUE)
    log_info("[.savePlots] ", prefix, " — significant terms: ", nSig)

    ## Always save full CSV regardless of significance
    write.csv(enrichObj@result,
              file.path(outDir, paste0(prefix, "_results.csv")),
              row.names = FALSE)

    if (nSig == 0) {
        log_info("[.savePlots] No significant terms — CSV saved, skipping plots")
        return(invisible(NULL))
    }

    ## Dotplot — works for both GSEA and ORA
    xVar <- if (type == "GSEA") "NES" else "GeneRatio"
    pDot <- enrichplot::dotplot(enrichObj,
                                showCategory = topN,
                                title        = paste(title, "— dotplot"),
                                x            = xVar) +
        ggplot2::theme_bw(base_size = dotBaseSize) +
        ggplot2::theme(
                     plot.title  = ggplot2::element_text(face = "bold"),
                     axis.text.y = ggplot2::element_text(size = axisTextSize))
    ggplot2::ggsave(
                 file.path(outDir, paste0(prefix, "_dotplot.png")),
                 plot   = pDot,
                 width  = 8,
                 height = min(3 + topN * 0.3, 14),
                 dpi    = dpi)

    ## Ridgeplot — GSEA only (requires ranked distribution per term)
    if (type == "GSEA") {
        tryCatch({
            pRidge <- enrichplot::ridgeplot(enrichObj,
                                            showCategory = topN) +
                ggplot2::labs(title = paste(title, "— ridgeplot"),
                              x     = "Rank metric") +
                ggplot2::theme_bw(base_size = 10) +
                ggplot2::theme(
                             plot.title  = ggplot2::element_text(face = "bold"),
                             axis.text.y = ggplot2::element_text(size = 8))
            ggplot2::ggsave(
                         file.path(outDir, paste0(prefix, "_ridgeplot.png")),
                         plot   = pRidge,
                         width  = 9,
                         height = min(3 + topN * 0.35, 16),
                         dpi    = 300)
        }, error = function(e)
            log_info("[.savePlots] ridgeplot failed: ", e$message))
    }

    ## NES barplot — GSEA only. Bars colored by direction (Up = red, Down =
    ## blue), restricted to significant terms (p.adjust < pCutoff), top N by
    ## |NES|.
    if (type == "GSEA") {
        tryCatch({
            resDf <- enrichObj@result
            resDf <- resDf[!is.na(resDf$p.adjust) & resDf$p.adjust < pCutoff, ]
            resDf <- resDf[order(abs(resDf$NES), decreasing = TRUE), ]
            resDf <- head(resDf, topN)
            resDf$Direction <- ifelse(resDf$NES > 0, "Up", "Down")
            resDf$Description <- factor(resDf$Description,
                                        levels = resDf$Description[order(resDf$NES)])
            pNes <- ggplot2::ggplot(resDf, ggplot2::aes(x = NES, y = Description,
                                                        fill = Direction)) +
                ggplot2::geom_bar(stat = "identity") +
                ggplot2::scale_fill_manual(values = c(Up = "#E8625A", Down = "#5B8DB8")) +
                ggplot2::geom_vline(xintercept = 0, linewidth = 0.4) +
                ggplot2::labs(title = paste(title, "— NES barplot"), x = "NES",
                             y = NULL, fill = NULL) +
                ggplot2::theme_bw(base_size = 11) +
                ggplot2::theme(
                             plot.title  = ggplot2::element_text(face = "bold"),
                             axis.text.y = ggplot2::element_text(size = 8))
            ggplot2::ggsave(
                         file.path(outDir, paste0(prefix, "_NESbarplot.png")),
                         plot   = pNes,
                         width  = 9,
                         height = max(4, nrow(resDf) * 0.35),
                         dpi    = 300)
        }, error = function(e)
            log_info("[.savePlots] NES barplot failed: ", e$message))
    }

    ## Enrichment map — requires >= 2 significant terms
    if (nSig >= 2) {
        tryCatch({
            enrichObj2 <- enrichplot::pairwise_termsim(enrichObj)
            pMap <- enrichplot::emapplot(
                                    enrichObj2,
                                    showCategory = min(topN, nSig)) +
                ggplot2::labs(title = paste(title, "— enrichment map")) +
                ggplot2::theme(
                             plot.title = ggplot2::element_text(face = "bold"))
            ggplot2::ggsave(
                         file.path(outDir, paste0(prefix, "_emapplot.png")),
                         plot   = pMap,
                         width  = 10,
                         height = 8,
                         dpi    = 300)
        }, error = function(e)
            log_info("[.savePlots] emapplot failed: ", e$message))
    }

    ## Individual enrichment plots for top 3 significant terms
    ## GSEA: gseaplot2. ORA: no individual term plots (not meaningful)
    if (type == "GSEA") {
        top3ids <- head(
            enrichObj@result$ID[enrichObj@result$p.adjust < pCutoff], 3)
        top3desc <- head(
            enrichObj@result$Description[
                                 enrichObj@result$p.adjust < pCutoff], 3)

        for (i in seq_along(top3ids)) {
            tryCatch({
                pGsea <- enrichplot::gseaplot2(
                                         enrichObj,
                                         geneSetID = top3ids[i],
                                         title     = top3desc[i])
                safeName <- gsub("[^A-Za-z0-9_]", "_",
                                 substr(top3desc[i], 1, 40))
                ggplot2::ggsave(
                             file.path(outDir,
                                       paste0(prefix, "_gseaplot_", safeName, ".png")),
                             plot   = pGsea,
                             width  = 8,
                             height = 5,
                             dpi    = 300)
            }, error = function(e)
                log_info("[.savePlots] gseaplot failed for '",
                         top3desc[i], "': ", e$message))
        }
    }
}
## Annotate Entrez IDs in enrichment result with gene symbols
## Works for both GSEA (core_enrichment) and ORA (geneID) columns.
## entrezToSym: named character vector, names = EntrezID, values = SYMBOL
.addGeneSymbols <- function(enrichObj, entrezToSym) {
    if (is.null(enrichObj) || nrow(enrichObj@result) == 0)
        return(enrichObj)

    geneCol <- if ("core_enrichment" %in% colnames(enrichObj@result)) {
                   "core_enrichment"   ## GSEA
               } else if ("geneID" %in% colnames(enrichObj@result)) {
                   "geneID"            ## ORA
               } else {
                   return(enrichObj)   ## unrecognised format — leave untouched
               }
    ## Skip if IDs already appear to be symbols (non-numeric)
    first_id <- strsplit(enrichObj@result[[geneCol]][1], "/")[[1]][1]
    if (!grepl("^[0-9]+$", first_id)) {
        enrichObj@result$geneSymbol <- enrichObj@result[[geneCol]]
        return(enrichObj)
    }

    enrichObj@result$geneSymbol <- vapply(
        enrichObj@result[[geneCol]],
        function(ids) {
            id_vec <- strsplit(ids, "/")[[1]]
            syms   <- entrezToSym[id_vec]
            ## Keep Entrez ID for any unmapped gene rather than NA
            syms[is.na(syms)] <- id_vec[is.na(syms)]
            paste(syms, collapse = "/")
        },
        character(1))
    enrichObj
}

