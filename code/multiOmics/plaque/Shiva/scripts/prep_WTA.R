## Shiva wrote this script to prepare WTA dataset for further analysis.
## Please run task preProteomics first.
## 2026-03-14
## 2026-12-08: pipeline mode for experiment 2026-12-08_reproduce_Sun
## (taskParams$aoiSource set). WTA counts come from the MAE built by prepRaw;
## the AOIs are the ones the protein pipeline kept (<aoiSource>/<cohort>/normSe.rds,
## i.e. after biology-informed QC), followed by an automatic WTA AOI QC: an AOI
## is dropped when the fraction of genes with more than 1 count (its detection
## rate) is below minDetectRate for its segment (AOIs with no RNA signal).
## Output goes to <experimentPath>/<task>/<Center|Ring>/ instead of the
## dataset folder. Without aoiSource the script behaves as before.

## Timing:
starTime <- Sys.time()
print("The data preparation started at:")
print(starTime)

## Legacy mode (Shiva, 2026-12-09): the non-pipeline branches below serve experiments
## from before 2026-12 and read files not shipped with the paper; the paper's
## experiment (2026-12-08_reproduce_Sun, run by reproduce_pipeline.R) never uses them.
pipelineMode <- !is.null(taskParams$aoiSource)
if(pipelineMode){
    cohort <- taskParams$cohort
    aoiSe <- readRDS(file.path(exCon$experimentPath, taskParams$aoiSource,
                               cohort, "normSe.rds"))
    mae <- readRDS(file.path(exCon$datasetPath, "mae", "mae.rds"))
    rnaSe <- mae[["RNA"]]
    aois <- intersect(colnames(aoiSe), colnames(rnaSe))
    log_info("[{task}] {length(aois)} of {ncol(aoiSe)} AOIs kept by ",
             "{taskParams$aoiSource} have WTA data")
    wtaExprAll <- as.data.frame(assay(rnaSe, "counts")[, aois])
    metaGene <- as.data.frame(rowData(rnaSe))
    cold <- as.data.frame(colData(aoiSe))[aois, ]
    ## Same AOI naming as before (leading zeros of the ROI number removed)
    newNames <- gsub("_(0+)([1-9][0-9]*_)", "_\\2", aois)
    colnames(wtaExprAll) <- newNames
    ## Old column names (used by normalization_WTA.R and de_WTA.R) next to
    ## the MAE ones (Group, RingDepth, SlideName, BrainRegion, ...).
    targetsAll <- data.frame(Sample_Name=newNames,
        slide_name=sub("_[0-9]+_[^_]+$", "", newNames),
        ROI=as.integer(cold$ROILabel), Segment=sub(".*_", "", newNames),
        Tissue_Type=cold$BrainRegion, Disease=cold$DiseaseCondition,
        Condition=cold$Group, Area=cold$AOISurfaceArea,
        cold[, setdiff(colnames(cold), "Samples")],
        row.names=newNames, check.names=FALSE)

    ## Automatic WTA AOI QC: detection rate per AOI (genes only, no NegProbes)
    isNeg <- grepl("NegProbe", rownames(wtaExprAll))
    detectRate <- colMeans(as.matrix(wtaExprAll[!isNeg, ]) > 1)
    minDetect <- unlist(taskParams$minDetectRate)[targetsAll$Segment]
    minDetect[is.na(minDetect)] <- 0
    aoiQc <- data.frame(Sample_Name=newNames, Segment=targetsAll$Segment,
        Group=targetsAll$Group, Disease=targetsAll$Disease,
        detectRate=detectRate, minDetectRate=minDetect,
        geneCounts=colSums(wtaExprAll[!isNeg, ]),
        negGeoMean=apply(as.matrix(wtaExprAll[isNeg, ]), 2,
                         function(x) exp(mean(log(pmax(x, 1))))),
        kept=detectRate >= minDetect)
    taskPath <- file.path(exCon$experimentPath, task)
    dir.create(taskPath, recursive=TRUE, showWarnings=FALSE)
    write.csv(aoiQc, file.path(taskPath, "wta_aoi_qc.csv"), row.names=FALSE)
    for(sg in unique(aoiQc$Segment))
        log_info("[{task}] {sg}: {sum(aoiQc$Segment == sg)} AOIs, ",
                 "{sum(aoiQc$Segment == sg & !aoiQc$kept)} dropped (detection rate < ",
                 "{unique(aoiQc$minDetectRate[aoiQc$Segment == sg])}): ",
                 paste(aoiQc$Sample_Name[aoiQc$Segment == sg & !aoiQc$kept], collapse=", "))
    pQc <- ggplot(aoiQc, aes(x=Segment, y=detectRate, colour=kept)) +
        geom_jitter(width=0.2, height=0, size=1.5) +
        geom_errorbar(aes(ymin=minDetectRate, ymax=minDetectRate), width=0.6,
                      colour="#d6604d", linewidth=0.6) +
        scale_colour_manual(values=c("TRUE"="grey40", "FALSE"="#d6604d")) +
        scale_y_continuous(labels=scales::percent_format(accuracy=1)) +
        labs(x=NULL, y="Genes with > 1 count", colour="Kept") +
        theme_classic(base_size=12)
    ggsave(file.path(taskPath, "wta_aoi_qc_detectRate.png"), plot=pQc,
           width=4.5, height=4, dpi=300)

    keep <- newNames[aoiQc$kept]
    isCenter <- targetsAll[keep, "Segment"] == "Center"
    segments <- list(
        Center=list(wtaExpr=wtaExprAll[, keep[isCenter]],
                    targets=targetsAll[keep[isCenter], ]),
        Ring=list(wtaExpr=wtaExprAll[, keep[!isCenter]],
                  targets=targetsAll[keep[!isCenter], ]))
}else{
    log_info("Preparing GeoMx WTA data from: ", taskParams$WTAfile)
    wtaDataPath <- file.path(exCon$datasetPath, "WTA")
    dir.create(wtaDataPath, recursive=TRUE, showWarnings=FALSE)
    ##Centers are not in qc
    qc <- read.csv(file.path(exCon$datasetPath,
                             "WTA_analysis_after_QC_step-2.csv"),
                    stringsAsFactors=FALSE, check.names=FALSE)
    colnames(qc) <- cleaNamesGeomx(colnames(qc))
    rownames(qc) <- qc[, "Sample_Name"]
    ##There are only two centers in this file that needs to be removed
    qc <- qc[!qc[, "Segment"] %in% "Center",]

    ##Reading sheet names:
    ##Raw data
    geomxExcelFile <- file.path(exCon$datasetPath, taskParams$WTAfile)
    sheetNames <- excel_sheets(geomxExcelFile)
    ##Reading and combining into a list:
    sheets <- list()
    for(sheet in sheetNames){
        df <- read_excel(geomxExcelFile, sheet=sheet,
                                      col_names=TRUE)
        colnames(df) <- cleaNamesGeomx(colnames(df))
        sheets[[sheet]] <- data.frame(df, check.names=FALSE)
    }

    combineDat <- sheets[["BioProbeCountMatrix"]]
    wtaDat <- combineDat[combineDat[, "AnalyteType"] %in% c("RNA","SpikeIn"),]
    rownames(wtaDat) <- wtaDat[, "ProbeDisplayName"]
    metaCols <- c("ProbeName", "ProbeDisplayName", "TargetName",
                  "HUGOSymbol", "Accessions", "GenomeBuild",
                  "GenomicPosition", "AnalyteType", "CodeClass",
                  "ProbePool", "TargetGroup", "GeneID")
    metaGene <- wtaDat[, metaCols]
    log_info("Removing meta data columns from the expression matrix..")
    wtaExprAll <- wtaDat[, -which(names(wtaDat) %in% metaCols)]
    log_info("Remove the leading zeros from the third segment")
    colnames(wtaExprAll) <- gsub("_(0+)([1-9][0-9]*_)", "_\\2",
                                 colnames(wtaExprAll))

    ##Victoria asked to include centers of proteomics in WTA: Center ROIs are
    ##matched against the proteomics target list; Ring ROIs (ring1/ring2) come
    ##straight from the QC csv, which already excludes Center. Both segments are
    ##independent of normOn (which only selects which one to normalize on later)
    ##and are always built together here.
    targetsPr <- get(load(file.path(exCon$datasetPath, "proteomics",
                                    "targets.RData")))
    centersPr <- targetsPr[grep("Center", rownames(targetsPr)),]
    centersPr[, "Sample_Name"] <- rownames(centersPr)
    mutualColm <- c("Sample_Name", "slidename", "ROI", "Segment",
                    "TissueType", "Disease", "Condition")
    centersPr <- centersPr[, mutualColm]
    print(centersPr[1:2,])

    intRoiCenter <- intersect(rownames(centersPr), colnames(wtaExprAll))
    intRoiRing   <- intersect(rownames(qc), colnames(wtaExprAll))

    segments <- list(
        Center=list(wtaExpr=wtaExprAll[, intRoiCenter], targets=centersPr[intRoiCenter,]),
        Ring=list(wtaExpr=wtaExprAll[, intRoiRing], targets=qc[intRoiRing,]))

}

for(nm in names(segments)){
    wtaExpr <- segments[[nm]][["wtaExpr"]]
    targets <- segments[[nm]][["targets"]]
    stopifnot(all(colnames(wtaExpr) == rownames(targets)))
    targets[, "Condition"] <- gsub("_", "", targets[,"Condition"])
    print(targets[1:4,])
    print(wtaExpr[1:4, 1:4])

    segDataPath <- if(pipelineMode) file.path(exCon$experimentPath, task, nm) else
                   file.path(wtaDataPath, nm)
    dir.create(segDataPath, recursive=TRUE, showWarnings=FALSE)
    save(wtaExpr, file=file.path(segDataPath, "wtaExpr.RData"))
    save(targets, file=file.path(segDataPath, "targets.RData"))
    save(metaGene, file=file.path(segDataPath, "metaGene.RData"))
    log_info("Saved WTA ", nm, " data to: ", segDataPath)
}
print(metaGene[1:2,])
