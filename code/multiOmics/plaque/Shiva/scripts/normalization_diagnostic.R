##Shiva wrote this script to test multiple normalization strategy on plaque.
##2026-06-19

## Timing:
starTime <- Sys.time()
print("The normalization diagnostics started at:")
print(starTime)

assayName <- paramsCom[["assay"]]
isRNA <- assayName == "RNA"
isProt <- assayName == "Protein"
maePath <- file.path(exCon$datasetPath, "mae")
savePath <- file.path(experimentPath, tasks, assayName)
dir.create(savePath, recursive=TRUE, showWarnings=FALSE)
log_info("assayName = {assayName} | savePath = {savePath}")
normalizedPath <- file.path(exCon$datasetPath, "normalized", assayName)
dir.create(normalizedPath, recursive=TRUE, showWarnings=FALSE)

## Extract parameters from taskParams
rleMedThresh <- taskParams[["rleMedThresh"]]
totalSigZThresh <- taskParams[["totalSigZThresh"]]
negProbeZThresh <- taskParams[["negProbeZThresh"]]
loqMinFrac <- taskParams[["loqMinFrac"]]
segmentLevels <- taskParams[["segmentCol"]][["levels"]]
segmentCol <- taskParams[["segmentCol"]][["col"]]
igGs <- taskParams[["igGs"]]
hkNames <- taskParams[["hkPr"]]

## Load MAE and extract the requested assay
mae <- readRDS(file.path(maePath, "mae.rds"))
assaySe <- mae[[assayName]]
log_info("[{assayName}] Loaded SE: {nrow(assaySe)} features x {ncol(assaySe)} samples")
cold <- colData(assaySe)

## Exclude ROIs matching ALL column-value filters within a group (AND logic),
## then union across groups (OR logic).
## e.g. a single AND-group:
##   excludeCond: {DiseaseCondition: ["NDC","DLB"], Group: ["HP_1","HP_2","HP_3"]}
##   drops rows where DiseaseCondition is NDC/DLB AND Group is HP_1/2/3.
## e.g. multiple OR'd AND-groups:
##   excludeCond:
##     - DiseaseCondition: ["NDC","DLB"]
##       Group: ["HP_1","HP_2","HP_3"]
##     - ScanLabel: ["7704_AD_w_NP_Gx1_008_3"]
##   drops rows matching the first group OR rows with that ScanLabel.
## A column filter can also be a substring match instead of an exact list:
##   - ScanLabel: {contains: "GX1"}
##   drops rows where ScanLabel contains "GX1" (case-insensitive).
excludeCond <- taskParams[["excludeCond"]]
if(!is.null(excludeCond) && length(excludeCond) > 0){
    isGroupList <- is.null(names(excludeCond)) || any(names(excludeCond) == "")
    excludeGroups <- if(isGroupList) excludeCond else list(excludeCond)

    toExclude <- rep(FALSE, nrow(cold))
    for(group in excludeGroups){
        groupExclude <- rep(TRUE, nrow(cold))
        for(col1 in names(group)){
            val <- group[[col1]]
            if(is.list(val) && !is.null(val[["contains"]])){
                groupExclude <- groupExclude & grepl(toupper(val[["contains"]]), toupper(cold[[col1]]), fixed=TRUE)
                log_info("excludeCond filter: {col1} contains '{val[['contains']]}' (case-insensitive)")
            } else {
                groupExclude <- groupExclude & (cold[[col1]] %in% val)
                log_info("excludeCond filter: {col1} %in% [{paste(val, collapse=', ')}]")
            }
        }
        toExclude <- toExclude | groupExclude
    }
    nRemoved <- sum(toExclude)
    log_info("Total ROIs removed by excludeCond: {nRemoved} / {nrow(cold)}")
    assaySe <- assaySe[, !toExclude]
    cold <- colData(assaySe)
}

## Subset samples based on taskParams$subset
## e.g. subset: Group: ["HC1", "HP1"]
subsetSpec <- taskParams[["subset"]]
if(!is.null(subsetSpec) && length(subsetSpec) > 0){
    for(col1 in names(subsetSpec)){
        keepVals <- subsetSpec[[col1]]
        cold <- cold[cold[, col1] %in% keepVals,]
        log_info("Subsetting on {col1} %in% [{paste(keepVals, collapse=', ')}]: keeping {nrow(cold)} samples")
        assaySe <- assaySe[, rownames(cold)]
        savePath <- file.path(savePath, names(subsetSpec))
        dir.create(savePath, recursive=TRUE, showWarnings=FALSE)
        
    }
}
log_info("[{assayName}] After subset: {nrow(assaySe)} features x {ncol(assaySe)} samples")
##browser()
if(isProt){
    normSe <- normalizeGeoMxProtein(protSe=assaySe, assayName="counts",
                                    iggNames=igGs, hkNames=hkNames,
                                    loqMinFrac=loqMinFrac,
                                    iggCvThresh=0.8, iggZThresh=3,
                                    segmentCol=segmentCol,
                                    savePath=savePath, segmentLevels=segmentLevels,
                                    rleMedThresh=rleMedThresh, totalSigZThresh=totalSigZThresh,
                                    removeOutliers=TRUE,
                                    normMethods=c("NegNorm", "HK", "Area"),
                                    pcaColorCols=taskParams$pcaColorCols)
}


saveRDS(normSe, file=file.path(normalizedPath, "normSe.rds"))
log_info("normSe saved to: {file.path(normalizedPath, 'normSe.rds')}")

cold <- as.data.frame(colData(normSe))
countsFilt <- assay(normSe, "countsFilt")
logFilt <- assay(normSe, "log2counts")
area1 <- assay(normSe, "areaNorm")
area2 <- assay(normSe, "log2areaNorm")
write.csv(area1, file=file.path(savePath, "areaNorm.csv"))
write.csv(area2, file=file.path(savePath, "log2areaNorm.csv"))
## Color palettes for PCA plots
diseasePal <- c(NDC="#2166ac", AD="#b2182b", DLB="#67a9cf", ALS="#ef8a62")
segmentPal <- c(Center="#2166ac", Ring1="#b2182b", Ring2="#67a9cf")
at8Pal <- c(AT8Pos="#2166ac", AT8Neg="#b2182b")

pcaAssays <- list(Raw="log2counts", NegNorm="log2NegNorm",
    HK="log2hkNorm", Area="log2areaNorm")
pcaAssays <- pcaAssays[sapply(pcaAssays, function(a) a %in% assayNames(normSe))]

for(nm in names(pcaAssays)){
    logMat <- assay(normSe, pcaAssays[[nm]])
    rowVars <- apply(logMat, 1, var, na.rm=TRUE)
    logMat  <- logMat[rowVars > 0, , drop=FALSE]
    if(ncol(logMat) < 3 || nrow(logMat) < 3) next

    pca <- prcomp(t(logMat), scale.=TRUE, center=TRUE)
    varExp <- round(summary(pca)$importance[2, 1:2] * 100, 1)

    pcaDf <- as.data.frame(pca$x[, 1:2])
    pcaDf$Samples <- rownames(pcaDf)
    pcaDf$DiseaseCondition <- cold[pcaDf$Samples, "DiseaseCondition"]
    pcaDf$RingDepth <- cold[pcaDf$Samples, "RingDepth"]
    pcaDf$AT8Status <- cold[pcaDf$Samples, "AT8Status"]

    ## Plot 1: color by DiseaseCondition
    p1 <- ggplot(pcaDf, aes(x=PC1, y=PC2, color=DiseaseCondition)) +
        geom_point(size=3, shape=16, alpha=0.85) +
        scale_color_manual(values=diseasePal, na.value="grey60", name="Disease") +
        labs(title=paste("PCA —", nm),
             x=paste0("PC1 (", varExp[1], "%)"),
             y=paste0("PC2 (", varExp[2], "%)")) +
        theme_bw(base_size=12) +
        theme(plot.title=element_text(face="bold"), panel.grid.minor=element_blank())
    ggsave(file.path(savePath, paste0("pca_disease_", nm, ".png")),
           plot=p1, width=6, height=5, dpi=500)

    ## Plot 2: color by RingDepth (Center/Ring1/Ring2)
    p2 <- ggplot(pcaDf, aes(x=PC1, y=PC2, color=RingDepth)) +
        geom_point(size=3, shape=16, alpha=0.85) +
        scale_color_manual(values=segmentPal, na.value="grey60", name="Segment") +
        labs(title=paste("PCA —", nm),
             x=paste0("PC1 (", varExp[1], "%)"),
             y=paste0("PC2 (", varExp[2], "%)")) +
        theme_bw(base_size=12) +
        theme(plot.title=element_text(face="bold"), panel.grid.minor=element_blank())
    ggsave(file.path(savePath, paste0("pca_segment_", nm, ".png")),
           plot=p2, width=6, height=5, dpi=500)

    log_info("PCA saved: pca_disease_{nm}.png + pca_segment_{nm}.png")
}

## ── Normalization factor plots 
## Derive per-AOI scale factors from colData.
## S2B factor = 1/iggGeoMeanFinal. Since negNormSf = globalIgg/iggGeoMeanFinal,
## we back-derive: 1/iggGeoMeanFinal = negNormSf / globalIgg.
## Then center to geometric mean = 1 so spread is comparable across methods.
if(all(c("negNormSf", "hkSf", "areaSf") %in% colnames(cold))){
    globalIgg <- exp(mean(log(cold$negNormSf * cold$iggGeoMean), na.rm=TRUE))
    s2bSf     <- cold$negNormSf / globalIgg   ## = 1/iggGeoMeanFinal, uncentered

    sfDf <- data.frame(
        Samples  = rep(rownames(cold), 4),
        Method   = rep(c("NegNorm", "HK", "Area", "S2B"), each=nrow(cold)),
        SF       = c(cold$negNormSf, cold$hkSf, cold$areaSf, s2bSf),
        RingDepth= rep(cold$RingDepth, 4),
        DiseaseCondition = rep(cold$DiseaseCondition, 4)
    )
    sfDf$Method <- factor(sfDf$Method, levels=c("NegNorm", "HK", "Area", "S2B"))

    methodPal <- c(NegNorm="#4575b4", HK="#d73027", Area="#1a9850", S2B="#f46d43")

    ## Plot 1: dot plot — each AOI as a dot, faceted by segment
    ## log10 y-scale handles extreme outliers while keeping bulk of points readable
    pSF1 <- ggplot(sfDf, aes(x=Method, y=SF, color=Method)) +
        geom_jitter(width=0.15, size=1.2, alpha=0.7) +
        geom_hline(yintercept=1, linetype="dashed", color="grey40", linewidth=0.5) +
        facet_wrap(~RingDepth) +
        scale_color_manual(values=methodPal) +
        scale_y_log10(breaks=c(0.01, 0.1, 1, 10, 100),
                      labels=c("0.01", "0.1", "1", "10", "100")) +
        labs(title="Normalization scale factors by method and segment",
             x=NULL, y="Scale factor (log10)") +
        theme_bw(base_size=11) +
        theme(plot.title=element_text(face="bold"), legend.position="none",
              strip.background=element_rect(fill="grey92"),
              panel.grid.minor=element_blank())
    ggsave(file.path(savePath, "SF1_normFactors_dots.png"),
           plot=pSF1, width=8, height=5, dpi=500)

} else {
    log_warn("Skipping normalization factor plots: negNormSf/hkSf/areaSf not all present in colData")
}

print("The normalization diagnostics took:")
print(Sys.time()-starTime)
beep(sound=2)
