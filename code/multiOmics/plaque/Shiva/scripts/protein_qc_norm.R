## Shiva wrote this script to run protein QC and normalization for the tasks
## proteinPass1 and proteinPass2. It replaces normalization_diagnostic.R
## (task normalizationDiag), which is kept for reference.
## 2026-12-08
##
## Both tasks run this same script; the only difference is in their params:
##   proteinPass1: all AOIs of each cohort.
##   proteinPass2: aoiExclusionFrom="bioInfQc", so the AOIs listed by the bioInfQc
##                 task in <experimentPath>/bioInfQc/<cohort>/aoi_exclusions.csv
##                 (column "Samples") are dropped first.
## Steps per cohort: IgG choice -> AOI QC -> LOQ protein filter ->
## Area, HK and NegNorm normalization (normalizeGeoMxProtein).
##
## Expects in the environment (set by runall.R): exCon, task, taskParams.
## Output per cohort: <experimentPath>/<task>/<cohort>/ with normSe.rds,
## summary.csv, the QC/normalization plots and tables, and scale-factor plots.

## Timing:
starTime <- Sys.time()
print(paste0("The ", task, " task started at:"))
print(starTime)

maePath <- file.path(exCon$datasetPath, "mae", "mae.rds")
taskPath <- file.path(exCon$experimentPath, task)
cohorts <- taskParams[["cohorts"]]
if(is.null(cohorts) || length(cohorts) == 0)
    stop("[", task, "] No cohorts defined in params$common$cohorts.")

## Settings shared by all cohorts; each cohort block overrides them.
cohortNames <- names(cohorts)
sharedParams <- taskParams[setdiff(names(taskParams), cohortNames)]

## Remove AOIs matching ALL column filters within a group (AND), unioned
## across groups (OR). A filter value is either a vector of exact values or
## list(contains="x") for a case-insensitive substring match.
excludeAois <- function(cold, excludeCond){
    if(is.null(excludeCond) || length(excludeCond) == 0)
        return(rep(FALSE, nrow(cold)))
    isGroupList <- is.null(names(excludeCond)) || any(names(excludeCond) == "")
    groups <- if(isGroupList) excludeCond else list(excludeCond)
    toExclude <- rep(FALSE, nrow(cold))
    for(group in groups){
        inGroup <- rep(TRUE, nrow(cold))
        for(col1 in names(group)){
            if(!col1 %in% colnames(cold))
                stop("[", task, "] excludeCond column not found: ", col1)
            val <- group[[col1]]
            if(is.list(val) && !is.null(val[["contains"]])){
                inGroup <- inGroup & grepl(toupper(val[["contains"]]),
                                           toupper(cold[[col1]]), fixed=TRUE)
            } else {
                inGroup <- inGroup & (cold[[col1]] %in% unlist(val))
            }
        }
        toExclude <- toExclude | inGroup
    }
    toExclude
}

## Keep only AOIs whose column values are in the given lists.
keepSubset <- function(cold, subsetSpec){
    keep <- rep(TRUE, nrow(cold))
    for(col1 in names(subsetSpec)){
        if(!col1 %in% colnames(cold))
            stop("[", task, "] subset column not found: ", col1)
        keep <- keep & (cold[[col1]] %in% unlist(subsetSpec[[col1]]))
    }
    keep
}

mae <- readRDS(maePath)
log_info("[{task}] Loaded MAE from {maePath}")

for(cohort in cohortNames){
    log_info("[{task}] ===== Cohort: {cohort} =====")
    cohortDef <- cohorts[[cohort]]
    cohortParams <- sharedParams
    if(!is.null(taskParams[[cohort]]))
        cohortParams <- modifyList(cohortParams, taskParams[[cohort]])

    savePath <- file.path(taskPath, cohort)
    dir.create(savePath, recursive=TRUE, showWarnings=FALSE)

    protSe <- mae[["Protein"]]
    cold <- colData(protSe)
    nAll <- ncol(protSe)

    ## 1. Cohort definition: excludeCond, then subset.
    dropCohort <- excludeAois(cold, cohortDef[["excludeCond"]])
    protSe <- protSe[, !dropCohort]
    if(!is.null(cohortDef[["subset"]]))
        protSe <- protSe[, keepSubset(colData(protSe), cohortDef[["subset"]])]
    log_info("[{task}] {cohort}: {ncol(protSe)} of {nAll} AOIs in cohort")

    ## 2. Pass 2 only: drop the AOIs that bioInfQc excluded.
    exclusionFrom <- cohortParams[["aoiExclusionFrom"]]
    nBioExcluded <- 0
    if(!is.null(exclusionFrom)){
        exclFile <- file.path(exCon$experimentPath, exclusionFrom, cohort,
                              "aoi_exclusions.csv")
        if(!file.exists(exclFile))
            stop("[", task, "] ", exclFile, " not found. Run task '",
                 exclusionFrom, "' before ", task, " in the same experiment.")
        excl <- read.csv(exclFile, stringsAsFactors=FALSE, check.names=FALSE)
        if(!"Samples" %in% colnames(excl))
            stop("[", task, "] ", exclFile, " must have a 'Samples' column.")
        unknown <- setdiff(excl$Samples, colnames(protSe))
        if(length(unknown) > 0)
            log_warn("[{task}] {length(unknown)} excluded AOI(s) not in this cohort: ",
                     paste(unknown, collapse=", "))
        nBioExcluded <- sum(colnames(protSe) %in% excl$Samples)
        protSe <- protSe[, !colnames(protSe) %in% excl$Samples]
        log_info("[{task}] {cohort}: removed {nBioExcluded} AOIs listed by ",
                 "{exclusionFrom}; {ncol(protSe)} AOIs enter QC")
    }
    nIn <- ncol(protSe)

    ## 3. Keep only the IgGs listed in igGs. normalizeGeoMxProtein adds every
    ## row named "IgG" to its background set, so unlisted IgGs are removed
    ## here; they are neither background nor protein.
    iggNames <- cohortParams[["igGs"]]
    if(is.null(iggNames) || length(iggNames) == 0)
        stop("[", task, "] igGs is empty for cohort ", cohort, ".")
    missingIgg <- setdiff(iggNames, rownames(protSe))
    if(length(missingIgg) > 0)
        stop("[", task, "] igGs not found in the data: ",
             paste(missingIgg, collapse=", "))
    allIgg <- grep("igg", rownames(protSe), ignore.case=TRUE, value=TRUE)
    unlistedIgg <- setdiff(allIgg, iggNames)
    if(length(unlistedIgg) > 0){
        log_info("[{task}] {cohort}: dropping IgGs not in igGs: ",
                 paste(unlistedIgg, collapse=", "))
        protSe <- protSe[!rownames(protSe) %in% unlistedIgg, ]
    }

    ## 4. QC and normalization.
    normSe <- normalizeGeoMxProtein(protSe=protSe, assayName="counts",
        iggNames=iggNames, hkNames=cohortParams[["hkPr"]],
        loqMinFrac=cohortParams[["loqMinFrac"]],
        iggCvThresh=cohortParams[["iggCvThresh"]],
        iggMinSegCor=cohortParams[["iggMinSegCor"]],
        iggZThresh=cohortParams[["iggZThresh"]],
        rleMedThresh=cohortParams[["rleMedThresh"]],
        totalSigZThresh=cohortParams[["totalSigZThresh"]],
        removeOutliers=TRUE,
        normMethods=cohortParams[["normMethods"]],
        segmentCol=cohortParams[["segmentCol"]][["col"]],
        segmentLevels=cohortParams[["segmentCol"]][["levels"]],
        pcaColorCols=cohortParams[["pcaColorCols"]],
        savePath=savePath)

    ## Record what produced this object.
    metadata(normSe)$run <- list(task=task, cohort=cohort,
        experiment=exCon$experiment, aoiExclusionFrom=exclusionFrom,
        nAoisCohort=nIn + nBioExcluded, nAoisBioExcluded=nBioExcluded,
        nAoisIn=nIn, nAoisOut=ncol(normSe), nProteinsOut=nrow(normSe),
        iggsDropped=unlistedIgg, params=cohortParams)
    saveRDS(normSe, file=file.path(savePath, "normSe.rds"))
    write.csv(assay(normSe, "areaNorm"), file=file.path(savePath, "areaNorm.csv"))
    write.csv(assay(normSe, "log2areaNorm"),
              file=file.path(savePath, "log2areaNorm.csv"))

    diag1 <- metadata(normSe)$normDiagnostics
    summaryDf <- data.frame(task=task, cohort=cohort,
        aoisInCohort=nIn + nBioExcluded, aoisRemovedByBioQc=nBioExcluded,
        aoisEnteringQc=nIn, aoisRemovedByQc=length(diag1$flaggedAois),
        aoisKept=ncol(normSe), proteinsTested=diag1$nProteinsRaw,
        proteinsKept=nrow(normSe),
        stableIggs=paste(diag1$stableIggs, collapse="; "))
    write.csv(summaryDf, file=file.path(savePath, "summary.csv"), row.names=FALSE)
    log_info("[{task}] {cohort}: {nIn} AOIs -> {ncol(normSe)} kept; ",
             "{diag1$nProteinsRaw} proteins tested -> {nrow(normSe)} kept; ",
             "stable IgGs: {paste(diag1$stableIggs, collapse=', ')}")

    ## 5. Scale factors by method and segment (Fig 2G). PCA and RLE plots per
    ## normalization are already made by normalizeGeoMxProtein (I_pca_*, I_rle_*).
    cold1 <- as.data.frame(colData(normSe))
    sfCols <- c(NegNorm="negNormSf", HK="hkSf", Area="areaSf")
    sfCols <- sfCols[sfCols %in% colnames(cold1)]
    if(length(sfCols) > 0){
        segCol <- cohortParams[["segmentCol"]][["col"]]
        facetCol <- if("RingDepth" %in% colnames(cold1) &&
                       !all(is.na(cold1$RingDepth))) "RingDepth" else segCol
        sfDf <- do.call(rbind, lapply(names(sfCols), function(m)
            data.frame(Samples=rownames(cold1), Method=m,
                       SF=cold1[[sfCols[[m]]]], Facet=cold1[[facetCol]])))
        sfDf$Method <- factor(sfDf$Method, levels=names(sfCols))
        pSF <- ggplot(sfDf, aes(x=Method, y=SF, color=Method)) +
            geom_jitter(width=0.15, size=1.2, alpha=0.7) +
            geom_hline(yintercept=1, linetype="dashed", color="grey40") +
            facet_wrap(~Facet) + scale_y_log10() +
            labs(title=paste0("Normalization scale factors (", cohort, ")"),
                 x=NULL, y="Scale factor (log10)") +
            theme_bw(base_size=11) +
            theme(plot.title=element_text(face="bold"), legend.position="none")
        ggsave(file.path(savePath, "normFactors_dots.png"),
               plot=pSF, width=8, height=5, dpi=300)

        ## 2026-12-10, Shiva: Fig 2G as in the paper: all AOIs of the cohort
        ## in one panel (plaque centers and rings together), HK / NegNorm /
        ## Area in the project colours. Horizontal jitter only (vertical
        ## jitter would move values on the log axis), with a fixed seed so
        ## the dots land in the same place on every run.
        pal <- paramsCom$colPalette
        methodCols <- c(HK=pal$orange, NegNorm=pal$blue, Area=pal$red)
        poolDf <- sfDf[sfDf$Method %in% names(methodCols) & !is.na(sfDf$SF), ]
        poolDf$Method <- factor(as.character(poolDf$Method),
                                levels=intersect(names(methodCols), levels(sfDf$Method)))
        pow10 <- function(b) parse(text=paste0("10^", signif(log10(b), 2)))
        pSFpool <- ggplot(poolDf, aes(x=Method, y=SF, color=Method)) +
            geom_point(position=position_jitter(width=0.35, height=0,
                                                seed=paramsCom$seed),
                       size=0.5) +
            scale_color_manual(values=methodCols) +
            scale_y_log10(breaks=10^seq(-3, 3, by=0.5), labels=pow10) +
            labs(x=NULL, y="Normalization factor") +
            theme_classic(base_size=11) +
            theme(legend.position="none",
                  axis.text=element_text(color="black"))
        ggsave(file.path(savePath, "normFactors_pooled.png"),
               plot=pSFpool, width=3.6, height=3.2, dpi=600)
        write.csv(cold1[, c(sfCols, facetCol), drop=FALSE],
                  file=file.path(savePath, "normFactors.csv"))
    }
}

print(paste0("The ", task, " task took:"))
print(Sys.time()-starTime)
