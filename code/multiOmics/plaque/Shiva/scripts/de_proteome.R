## Shiva created this script to perform DE analysis using lumma.
##2026-03-13
##RUN NORMALIZATION FIRST!!!


## Timing:
starTime <- Sys.time()
print("The DE started at:")
print(starTime)

log_info("DE analysis on GeoMx data...")
## Legacy mode (Shiva, 2026-12-09): the non-pipeline branches below serve experiments
## from before 2026-12 and read files not shipped with the paper; the paper's
## experiment (2026-12-08_reproduce_Sun, run by reproduce_pipeline.R) never uses them.
pipelineMode <- !is.null(taskParams[["inputTask"]])
if(pipelineMode){
    normSe <- readRDS(file.path(exCon$experimentPath, taskParams$inputTask,
                                cohort, "normSe.rds"))
}else{
    assayName <- paramsCom[["assay"]]
    normalizedPath <- file.path(exCon$datasetPath, "normalized", assayName)
    normSe <- readRDS(file.path(normalizedPath, "normSe.rds"))
}
targets <- as.data.frame(colData(normSe))

mainVar <- taskParams$mainVar
batch <- taskParams$batch
conditions <- taskParams$conditions
confounds <- taskParams$confounds
subsets <- taskParams$subset

## Use adjusted p-value for AT8Status comparisons; raw p-value for all others
pvCol <- if(!is.null(taskParams$pvCol)) taskParams$pvCol else
         if(mainVar == "AT8Status") "adj.P.Val" else "P.Value"
log_info("mainVar={mainVar} — using p-value column: {pvCol}")

## Subset targets (and expression)
if(!is.null(subsets)){
    targets1 <- targets
    for(col1 in names(subsets)){
        log_info("Subsetting ", col1, " to: ", paste(subsets[[col1]], collapse=", "))
        targets1 <- targets1[targets1[, col1] %in% subsets[[col1]], ]
    }
}else{
    targets1 <- targets
}

## Base save path (normalization subfolders added per method below)
outRoot <- if(pipelineMode) file.path(exCon$experimentPath, task, cohort) else
           file.path(experimentPath, tasks)
baseDeDir <- file.path(outRoot, paste0("batch=", batch),
                       paste0("confounding=", paste(confounds, collapse="_")))

## Log2 assays to run DE on: name → assay key in normSe
deAssays <- list(NegNorm = "log2NegNorm", HK= "log2hkNorm", Area= "log2areaNorm")          ## log2-transformed below since no log2s2b stored
## taskParams$methods picks (and orders) the normalizations; Raw = log2(counts+1).
if(!is.null(taskParams$methods))
    deAssays <- c(deAssays, Raw="log2counts")[unlist(taskParams$methods)]
## Keep only assays that exist
deAssays <- deAssays[sapply(deAssays, function(a) a %in% assayNames(normSe))]
log_info("Running DE on normalizations: ", paste(names(deAssays), collapse=", "))

allResults  <- list()
allLogMats  <- list()  ## store per-normMethod expression matrices for heatmaps

for(normMethod in names(deAssays)){
    log_info("=== DE: {normMethod} ===")
    rawMat <- assay(normSe, deAssays[[normMethod]])
    ## S2B has no stored log2 version — transform here
    logMat <- if(normMethod == "S2B") log2(rawMat + 1) else rawMat
    ## Align expression to (possibly subsetted) targets
    logMat1 <- logMat[, rownames(targets1), drop=FALSE]

    savePath <- file.path(baseDeDir, normMethod)
    dir.create(savePath, recursive=TRUE, showWarnings=FALSE)

    if(!is.null(conditions)){
        p1 <- performDEs(target=targets1, exprsn=logMat1, mainVar=mainVar,
                         subsets=conditions, confounds=confounds,
                         savePath=savePath,
                         batch=batch, pvalue=taskParams$pvThreshold, legends=NULL)
    }else{
        p1 <- performDE(target=targets1, exprsn=logMat1, mainVar=mainVar,
                        confounds=confounds, batch=batch,
                        pvalue=taskParams$pvThreshold,
                        savePath=savePath, legends=NULL)
    }
    allResults[[normMethod]] <- p1
    allLogMats[[normMethod]] <- logMat1
    log_info("DE complete for {normMethod} — saved to {savePath}")
}
##browser()
renameMap <- c("Amyloid_Beta_1_42"="Aβ1-42",
               "Podoplanin_gp36"= "Podoplanin", "Tdp_43"="TDP-43", "HLA_DR"="HLA-DR",
               "HLA_C"="HLA-C", "EGFR_phospho_Y1068"="EGFR (pY1068)",
               "alpha_smooth_muscle_Actin"="α-SMA",
               ## names as in Initial_Dataset_Updated_7-9-26
               "Amyloid-Beta 1-42"="Aβ1-42", "Podoplanin / gp36"="Podoplanin",
               "Tdp-43"="TDP-43", "EGFR (phospho Y1068)"="EGFR (pY1068)",
               "alpha smooth muscle Actin"="α-SMA")

renameProteins <- function(x) {
    ifelse(x %in% names(renameMap), renameMap[x], x)
}

for(normMethod in names(allResults)){
    p1 <- allResults[[normMethod]]
    savePath <- file.path(baseDeDir, normMethod)

    allDe <- NULL
    for(n1 in names(p1)){
        deDat <- p1[[n1]][["de"]][["deRes"]][[1]][["all"]]
        deDat$protein <- renameProteins(rownames(deDat))
        deDat$comparison <- n1
        deDat$logFC <- -deDat$logFC  ## flip: HCvsHP → HPvsHC (plaque vs control)
        deDat$pvalue <- deDat[[pvCol]]
        deDat <- deDat[, c("protein", "comparison", "logFC", "pvalue")]
        allDe <- rbind(allDe, deDat)
    }

    ## Union of DE proteins significant in any comparison (p < 0.05, unadjusted)
    deProteins <- unique(allDe$protein[allDe$pvalue < taskParams$pvThreshold])
    log_info("{normMethod}: {length(deProteins)} DE proteins ({pvCol} < {taskParams$pvThreshold})")

    plotDat <- allDe %>% filter(protein %in% deProteins) %>%
        mutate(negLog10P = -log10(pvalue),
               protein    = factor(protein, levels=sort(unique(protein))),
               comparison = factor(comparison, levels=names(p1)))

    plotDat %>% group_by(comparison) %>%
        summarise(min_fc=min(logFC), max_fc=max(logFC),
                  min_p=min(negLog10P), max_p=max(negLog10P)) %>%
        print()

    fc_max <- ceiling(max(abs(plotDat$logFC), na.rm=TRUE) * 10) / 10
    fc_limits <- c(-fc_max, fc_max)

    proteinsOrdered <- sort(unique(as.character(plotDat$protein)))
    pageSize <- 50
    nPages   <- ceiling(length(proteinsOrdered) / pageSize)

    makeBubble <- function(dat, fc_limits, pvCol){
        ggplot(dat, aes(x=comparison, y=protein, size=negLog10P, fill=logFC)) +
            geom_point(shape=21, colour="grey40", stroke=0.3) +
            scale_fill_gradient2(low="#2166ac", mid="white", high="#d6604d",
                                 midpoint=0, limits=fc_limits, oob=scales::squish,
                                 name="log2(fc)") +
            scale_size_continuous(range=c(1, 12), breaks=c(0.1, 1, 10, 15),
                                  name=paste0("-log10(", pvCol, ")")) +
            labs(x=NULL, y=NULL) +
            theme_bw(base_size=11) +
            theme(panel.grid.major=element_blank(),
                  panel.grid.minor=element_blank(),
                  panel.border=element_rect(colour="grey60"),
                  axis.text.x=element_text(angle=0, hjust=0.5),
                  legend.position="right", legend.key.height=unit(0.4, "cm")) +
            guides(fill=guide_colorbar(order=1, barwidth=0.8, barheight=5),
                   size=guide_legend(order=2, override.aes=list(fill="grey50")))
    }

    for(pg in seq_len(nPages)){
        pgProteins <- proteinsOrdered[((pg-1)*pageSize+1):min(pg*pageSize, length(proteinsOrdered))]
        pgDat <- plotDat %>% filter(as.character(protein) %in% pgProteins) %>%
            mutate(protein=factor(protein, levels=pgProteins))
        pgPlot  <- makeBubble(pgDat, fc_limits, pvCol)
        pgHeight <- max(4, length(pgProteins) * 0.25 + 1.5)
        pgSuffix <- if(nPages > 1) paste0("_p", pg) else ""
        ggsave(file.path(savePath, paste0("bubble_DE_allZones", pgSuffix, ".png")),
               plot=pgPlot, width=6, height=pgHeight, dpi=500)
    }
    log_info("Bubble plot saved for {normMethod} ({nPages} page(s), {length(proteinsOrdered)} proteins)")

    ## ── ComplexHeatmap — one per comparison 
    diseasePal <- c(NDC="#2166ac", AD="#b2182b", DLB="#67a9cf", ALS="#ef8a62")
    condCol <- if(!is.null(conditions)) names(conditions)[1] else NULL
    logMat1 <- allLogMats[[normMethod]]
    colFun <- colorRamp2(seq(-2, 2, length.out=11),
                             rev(RColorBrewer::brewer.pal(11, "RdBu")))

    ## Global mainVar levels (used for ordering within each comp)
    mainVarLevels <- sort(unique(targets1[[mainVar]]))

    for(comp in names(p1)){
        ## DE table for this specific comparison
        compDe       <- p1[[comp]][["de"]][["deRes"]][[1]][["all"]]
        compDe$logFC <- -compDe$logFC   ## flip: control→treatment direction

        deIdx <- !is.na(compDe[[pvCol]]) & compDe[[pvCol]] < taskParams$pvThreshold
        nDe   <- sum(deIdx)
        log_info("  Heatmap [{normMethod} / {comp}]: {nDe} DE proteins")
        if(nDe < 2) next

        deRows <- compDe[deIdx, , drop=FALSE]
        if(nDe > 15){
            deRows <- deRows[order(deRows[[pvCol]]), ][1:15, ]
            log_info("  [{comp}] Capping heatmap to top 15 by {pvCol}")
        }
        origNames <- rownames(deRows)
        dispNames <- renameProteins(origNames)
        deLogFC   <- setNames(deRows$logFC, dispNames)

        ## Samples for this comparison, sorted by mainVar levels (first level first)
        if(!is.null(condCol)){
            compSamples <- rownames(targets1)[targets1[[condCol]] == comp]
        } else {
            compSamples <- rownames(targets1)
        }
        mainVarVec  <- targets1[compSamples, mainVar]
        compSamples <- compSamples[order(factor(mainVarVec, levels=mainVarLevels))]
        mainVarVec  <- targets1[compSamples, mainVar]

        ## Build palette only from levels present in this comparison
        compMainLevels <- intersect(mainVarLevels, unique(mainVarVec))
        mainVarPal     <- setNames(c("#4393c3", "#d6604d")[seq_along(compMainLevels)],
                                   compMainLevels)

        ## Column metadata after sort
        compTargets  <- targets1[compSamples, , drop=FALSE]
        diseaseVec   <- compTargets[["DiseaseCondition"]]
        usedDiseases <- intersect(names(diseasePal), unique(diseaseVec))

        srcMat <- logMat1

        ## Subset to DE proteins and sorted samples, z-score per row
        exprMat <- srcMat[origNames, compSamples, drop=FALSE]
        rownames(exprMat) <- dispNames
        exprMat <- t(scale(t(exprMat)))

        ## Column annotation: mainVar + DiseaseCondition
        annoList <- list(mainVarVec, diseaseVec)
        names(annoList) <- c(mainVar, "Disease")
        colList  <- setNames(list(mainVarPal, diseasePal[usedDiseases]),
                             c(mainVar, "Disease"))
        colAnno  <- HeatmapAnnotation(df=data.frame(annoList, check.names=FALSE),
            col=colList, annotation_name_side="left", show_legend=TRUE)

        ## Row annotation: barplot of log2FC, red=up, blue=down
        fcFill  <- ifelse(deLogFC > 0, "#d6604d", "#2166ac")
        rowAnno <- rowAnnotation(log2FC = anno_barplot(
                deLogFC, gp= gpar(fill=fcFill, col=NA),
                axis_param  = list(side="bottom"),
                width= unit(2.5, "cm")), annotation_name_rot = 0)

        ## Save to comparison-specific subfolder within normMethod folder
        htDir  <- file.path(savePath, comp)
        dir.create(htDir, recursive=TRUE, showWarnings=FALSE)
        htFile <- file.path(htDir, "heatmap.png")

        ht <- Heatmap(exprMat, name= "z-score",  col= colFun,
            top_annotation= colAnno, right_annotation = rowAnno,
            show_column_names = FALSE, row_names_gp= gpar(fontsize=8),
            column_title= paste(normMethod, "–", comp),
            cluster_rows= TRUE, cluster_columns  = FALSE,  
            border= TRUE, heatmap_legend_param=list(title="z-score",
                                                    direction="vertical"))

        htHeight <- max(4, nDe * 0.22 + 2)
        png(htFile, width=2200, height=1800, res=300)
        draw(ht, merge_legend=TRUE)
        dev.off()
        log_info("  Heatmap saved: {comp}/heatmap.png ({nDe} proteins)")
    }
} ## end normMethod loop

## ── Venn diagram: DE proteins shared across normalization methods ─────────────
log_info("Building Venn diagram of DE proteins across normalization methods...")

deByMethod <- lapply(names(allResults), function(nm) {
    p1 <- allResults[[nm]]
    deProts <- character(0)
    for(n1 in names(p1)){
        deDat <- p1[[n1]][["de"]][["deRes"]][[1]][["all"]]
        sig   <- rownames(deDat)[!is.na(deDat[[pvCol]]) & deDat[[pvCol]] < taskParams$pvThreshold]
        deProts <- union(deProts, renameProteins(sig))
    }
    deProts
})
names(deByMethod) <- names(allResults)

log_info("DE protein counts per method: ",
         paste(names(deByMethod), sapply(deByMethod, length), sep="=", collapse=", "))

allProts  <- unique(unlist(deByMethod))
universeN <- nrow(normSe)   ## total proteins tested

stRes <- supertest(deByMethod, n=universeN)
upsetFile <- file.path(baseDeDir, "upset_DE_methods.png")
png(upsetFile, width=3000, height=1800, res=300)
plot(stRes, Layout= "landscape", degree= c(1, 2, 3, 4),
     sort.by="size", main="DE proteins (p < 0.05) across normalization methods")
dev.off()
log_info("UpSet plot saved: {upsetFile}")

## ── Venn diagram — one fill color per normalization method 
methodColors <- c(NegNorm="#4575b4", HK="#d73027", Area="#1a9850", Raw="#984ea3")
usedColors   <- methodColors[names(deByMethod)]

vennFile <- file.path(baseDeDir, "venn_DE_methods.png")
vennGrob <- venn.diagram(x= deByMethod, filename = NULL,
    fill= unname(usedColors), alpha= 0.35,
    col= "white", cex= 1.1, fontfamily= "sans", cat.cex= .2,
    cat.fontfamily="sans", cat.col= unname(usedColors),
    main="DE proteins across normalization methods",
    main.cex=1.3,main.fontface = "bold")
png(vennFile, width=2400, height=2400, res=300)
grid.draw(vennGrob)
dev.off()
log_info("Venn diagram saved: {vennFile}")

## 2026-12-10, Shiva: Venn as in the paper (Figs 2H, 3F) when vennPaper is
## set: three equal circles (not area-scaled), sets in vennPaper$order (1st
## top left, 2nd top right, 3rd bottom), project colours, black labels, no
## title. Without vennPaper$comparisons: all comparisons together
## (venn_DE_methods_paper.png); with it: one per listed comparison
## (venn_DE_methods_paper_<comparison>.png, below).
vp <- taskParams$vennPaper
drawVennPaper <- function(sets, outFile){
    vOrder <- intersect(unlist(vp$order), names(sets))
    if(length(vOrder) != 3)
        stop("[", task, "] vennPaper$order must name 3 of the methods: ",
             paste(names(sets), collapse=", "))
    vCols <- unlist(vp$colors)[vOrder]
    mkVenn <- function(alpha) venn.diagram(x=sets[vOrder], filename=NULL,
        scaled=FALSE, euler.d=FALSE,
        fill=unname(vCols), alpha=alpha, col="transparent",   ## no outline
        cex=1.6, fontfamily="sans",
        cat.cex=1.6, cat.fontfamily="sans", cat.col="black",
        cat.pos=c(-25, 25, 180), cat.dist=c(0.06, 0.06, 0.04),
        margin=0.06)
    ## Palette colours (same as normFactors_pooled) at vennPaper$alpha
    ## (default 0.7: lighter fills, overlaps blend, as in the paper). ragg,
    ## not png(): the macOS Quartz png() device shifts colours (#DE9960 came
    ## out as #D5874E).
    vAlpha <- if(is.null(vp$alpha)) 0.7 else vp$alpha
    ragg::agg_png(outFile, width=2000, height=2000, res=400)
    grid.draw(mkVenn(vAlpha))
    dev.off()
    log_info("Paper-style Venn saved: {outFile}")
}
if(!is.null(vp) && is.null(vp$comparisons))
    drawVennPaper(deByMethod, file.path(baseDeDir, "venn_DE_methods_paper.png"))

## 2026-12-08: one Venn per comparison as well (Fig 2H is plaque Center only).
if(length(names(allResults[[1]])) > 1){
    for(comp in names(allResults[[1]])){
        deByComp <- lapply(names(allResults), function(nm){
            deDat <- allResults[[nm]][[comp]][["de"]][["deRes"]][[1]][["all"]]
            renameProteins(rownames(deDat)[!is.na(deDat[[pvCol]]) &
                                           deDat[[pvCol]] < taskParams$pvThreshold])
        })
        names(deByComp) <- names(allResults)
        log_info("DE protein counts in {comp}: ",
                 paste(names(deByComp), sapply(deByComp, length), sep="=", collapse=", "),
                 "; in all: {length(Reduce(intersect, deByComp))}")
        vennGrob <- venn.diagram(x= deByComp, filename = NULL,
            fill= unname(methodColors[names(deByComp)]), alpha= 0.35,
            col= "white", cex= 1.1, fontfamily= "sans", cat.cex= .2,
            cat.fontfamily="sans", cat.col= unname(methodColors[names(deByComp)]),
            main=paste0("DE proteins across normalization methods: ", comp),
            main.cex=1.3,main.fontface = "bold")
        png(file.path(baseDeDir, paste0("venn_DE_methods_", comp, ".png")),
            width=2400, height=2400, res=300)
        grid.draw(vennGrob)
        dev.off()
        if(!is.null(vp) && comp %in% unlist(vp$comparisons))
            drawVennPaper(deByComp, file.path(baseDeDir,
                                              paste0("venn_DE_methods_paper_", comp, ".png")))
    }
}

print("The DE analysis took:")
print(Sys.time()-starTime)
beep(sound=2)
