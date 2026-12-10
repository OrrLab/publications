## Shiva wrote this script for the task stabilityAudit.
## 2026-12-08
##
## Question: are the references behind each normalization stable, so that
## normalizing to them does not remove biology?
##   HK (housekeeping) proteins: should not differ across biological groups.
##   IgGs (NegNorm): should not differ across groups and should track the
##                   nonspecific signal (here: total target counts).
##   Area: only meaningful if AOI areas actually differ.
## Runs on the pass-1 AOIs kept by bioInfQc. HK and IgG rows are not in
## normSe (it holds signal proteins only), so their counts are read from the
## MAE; "areaNorm" multiplies them by the pass-1 Area scale factor.
##
## Expects in the environment (set by runall.R): exCon, task, taskParams.
## Output per cohort, in <experimentPath>/stabilityAudit/<cohort>/:
##   reference_tests.csv       Kruskal-Wallis per HK/IgG across groupCol (Fig S3)
##   dunn_vs_reference.csv     Dunn test of each group vs reference (Fig S3)
##   concordance_HK.csv/.png   Spearman among HK proteins (Figs 2B, S2A)
##   concordance_IgG.csv/.png  Spearman among IgGs (Figs 2D, 3D, S2B)
##   zscore_heatmap.png        mean z-score per group (Figs 2C, 2E, 3B, 3C)
##   violins.png               HK/IgG per group (Fig S3)
##   igg_vs_total.png          IgG geomean vs total target counts (Fig 3E), on assay
##   recommendation.csv        rule-based method vs chosenMethod

## Timing:
starTime <- Sys.time()
print(paste0("The ", task, " task started at:"))
print(starTime)

taskPath <- file.path(exCon$experimentPath, task)
inputTask <- taskParams[["inputTask"]]
if(is.null(inputTask)) inputTask <- "proteinPass1"
cohorts <- taskParams[["cohorts"]]
if(is.null(cohorts) || length(cohorts) == 0)
    stop("[", task, "] No cohorts defined in params$common$cohorts.")
cohortNames <- names(cohorts)
sharedParams <- taskParams[setdiff(names(taskParams), cohortNames)]

mae <- readRDS(file.path(exCon$datasetPath, "mae", "mae.rds"))
countsAll <- assay(mae[["Protein"]], "counts")

geoMean1 <- function(x) exp(mean(log(pmax(x, 1)), na.rm=TRUE))

## Tile plot of a square matrix (correlations) with values printed.
plotTile <- function(m, title, fileName, limits=c(-1, 1)){
    df <- data.frame(row=rep(rownames(m), ncol(m)),
                     col=rep(colnames(m), each=nrow(m)), value=as.vector(m))
    df$row <- factor(df$row, levels=rev(rownames(m)))
    df$col <- factor(df$col, levels=colnames(m))
    p <- ggplot(df, aes(x=col, y=row, fill=value)) + geom_tile(color="white") +
        geom_text(aes(label=round(value, 2)), size=3) +
        scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b",
                             limits=limits) +
        labs(title=title, x=NULL, y=NULL, fill=NULL) + theme_minimal(base_size=11) +
        theme(axis.text.x=element_text(angle=45, hjust=1),
              plot.title=element_text(face="bold"))
    ggsave(fileName, plot=p, width=1.1 * ncol(m) + 2.5,
           height=0.9 * nrow(m) + 1.8, dpi=300)
}

for(cohort in cohortNames){
    log_info("[{task}] ===== Cohort: {cohort} =====")
    if(is.null(taskParams[[cohort]])){
        log_info("[{task}] {cohort}: no params; skipped")
        next
    }
    cp <- modifyList(sharedParams, taskParams[[cohort]])
    savePath <- file.path(taskPath, cohort)
    dir.create(savePath, recursive=TRUE, showWarnings=FALSE)
    groupCol <- cp[["groupCol"]]
    reference <- cp[["reference"]]
    alpha <- cp[["alpha"]]

    ## 1. AOIs: pass-1 kept AOIs minus bioInfQc exclusions.
    normFile <- file.path(exCon$experimentPath, inputTask, cohort, "normSe.rds")
    if(!file.exists(normFile))
        stop("[", task, "] ", normFile, " not found. Run task '", inputTask,
             "' before ", task, ".")
    normSe <- readRDS(normFile)
    keep <- colnames(normSe)
    if(!is.null(cp[["aoiExclusionFrom"]])){
        exclFile <- file.path(exCon$experimentPath, cp[["aoiExclusionFrom"]],
                              cohort, "aoi_exclusions.csv")
        if(!file.exists(exclFile))
            stop("[", task, "] ", exclFile, " not found. Run task '",
                 cp[["aoiExclusionFrom"]], "' before ", task, ".")
        excl <- read.csv(exclFile, stringsAsFactors=FALSE)
        keep <- setdiff(keep, excl$Samples)
    }
    cold <- as.data.frame(colData(normSe))[keep, , drop=FALSE]
    if(!groupCol %in% colnames(cold))
        stop("[", task, "] groupCol '", groupCol, "' not in colData.")
    grp <- factor(cold[[groupCol]])
    if(!reference %in% levels(grp))
        stop("[", task, "] reference '", reference, "' not a level of ", groupCol)
    grp <- relevel(grp, ref=reference)
    log_info("[{task}] {cohort}: {length(keep)} AOIs; groups: ",
             paste(names(table(grp)), table(grp), sep="=", collapse=", "))

    ## 2. HK and IgG matrix (all IgGs, marking the ones used for background).
    runParams <- metadata(normSe)$run$params
    hkNames <- runParams[["hkPr"]]
    usedIggs <- runParams[["igGs"]]
    allIggs <- grep("igg", rownames(countsAll), ignore.case=TRUE, value=TRUE)
    refMat <- countsAll[c(hkNames, allIggs), keep, drop=FALSE]
    if(identical(cp[["assay"]], "areaNorm")){
        refMat <- sweep(refMat, 2, cold$areaSf, "*")
    } else if(!identical(cp[["assay"]], "counts")){
        stop("[", task, "] assay must be 'counts' or 'areaNorm'.")
    }
    refType <- setNames(c(rep("HK", length(hkNames)), rep("IgG", length(allIggs))),
                        rownames(refMat))
    refUsed <- refType == "HK" | rownames(refMat) %in% usedIggs

    ## 3. Kruskal-Wallis across groups, and Dunn vs reference.
    longDf <- data.frame(probe=rep(rownames(refMat), times=ncol(refMat)),
        Samples=rep(colnames(refMat), each=nrow(refMat)),
        value=as.vector(refMat), group=rep(grp, each=nrow(refMat)))
    kwDf <- do.call(rbind, lapply(rownames(refMat), function(pr){
        d <- longDf[longDf$probe == pr, ]
        kt <- kruskal.test(value ~ group, data=d)
        data.frame(probe=pr, type=refType[[pr]], usedForBackground=refUsed[[pr]],
                   kwStatistic=unname(kt$statistic), p=kt$p.value)
    }))
    kwDf$pAdj <- p.adjust(kwDf$p, method=cp[["pAdjust"]])
    kwDf$differsAcrossGroups <- kwDf$pAdj < alpha
    write.csv(kwDf, file.path(savePath, "reference_tests.csv"), row.names=FALSE)

    dunnDf <- do.call(rbind, lapply(rownames(refMat), function(pr){
        d <- longDf[longDf$probe == pr, ]
        dt <- as.data.frame(rstatix::dunn_test(d, value ~ group,
                                               p.adjust.method=cp[["pAdjust"]]))
        dt <- dt[dt$group1 == reference | dt$group2 == reference, ]
        data.frame(probe=pr, type=refType[[pr]],
                   group=ifelse(dt$group1 == reference, dt$group2, dt$group1),
                   reference=reference, z=dt$statistic, p=dt$p, pAdj=dt$p.adj)
    }))
    write.csv(dunnDf, file.path(savePath, "dunn_vs_reference.csv"), row.names=FALSE)

    ## 4. Concordance (Spearman) among HK and among IgGs.
    for(tp in c("HK", "IgG")){
        m <- refMat[refType == tp, , drop=FALSE]
        if(nrow(m) < 2) next
        cm <- cor(t(m), method="spearman")
        write.csv(cm, file.path(savePath, paste0("concordance_", tp, ".csv")))
        plotTile(cm, paste0(tp, " concordance, Spearman (", cohort, ")"),
                 file.path(savePath, paste0("concordance_", tp, ".png")))
    }

    ## 5. Mean z-score per group of log2(value+1), and violins.
    zMat <- t(scale(t(log2(refMat + 1))))
    zMean <- sapply(levels(grp), function(g)
        rowMeans(zMat[, grp == g, drop=FALSE], na.rm=TRUE))
    zDf <- data.frame(probe=rep(rownames(zMean), ncol(zMean)),
                      group=rep(colnames(zMean), each=nrow(zMean)),
                      z=as.vector(zMean),
                      type=rep(refType[rownames(zMean)], ncol(zMean)))
    zDf$probe <- factor(zDf$probe, levels=rev(rownames(zMean)))
    zDf$group <- factor(zDf$group, levels=levels(grp))
    pZ <- ggplot(zDf, aes(x=group, y=probe, fill=z)) + geom_tile(color="white") +
        geom_text(aes(label=round(z, 2)), size=3) +
        scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b") +
        facet_grid(type ~ ., scales="free_y", space="free_y") +
        labs(title=paste0("Mean z-score of HK and IgG by ", groupCol, " (", cohort, ")"),
             x=NULL, y=NULL, fill="mean z") + theme_minimal(base_size=11) +
        theme(plot.title=element_text(face="bold"))
    ggsave(file.path(savePath, "zscore_heatmap.png"), plot=pZ,
           width=1.2 * nlevels(grp) + 3.5, height=0.35 * nrow(refMat) + 2, dpi=300)

    longDf$type <- refType[longDf$probe]
    pV <- ggplot(longDf, aes(x=group, y=log2(value + 1), fill=group)) +
        geom_violin(alpha=0.6, trim=TRUE) +
        geom_boxplot(width=0.12, fill="white", outlier.size=0.3) +
        facet_wrap(~probe, scales="free_y") +
        labs(title=paste0("HK and IgG by ", groupCol, " (", cohort, ", ",
                          cp[["assay"]], ")"), x=NULL,
             y=paste0("log2(", cp[["assay"]], " + 1)")) +
        theme_bw(base_size=10) +
        theme(legend.position="none", plot.title=element_text(face="bold"),
              axis.text.x=element_text(angle=45, hjust=1))
    ggsave(file.path(savePath, "violins.png"), plot=pV, width=11, height=8, dpi=300)

    ## 6. IgG geomean (used IgGs) vs total target counts (Fig 3E), on the
    ## cohort's assay. On raw counts of AOIs with different sizes both would
    ## scale with area, so plaque uses area-normalized values.
    iggGeo <- apply(refMat[usedIggs, , drop=FALSE], 2, geoMean1)
    totalCounts <- colSums(assay(normSe, "countsFilt")[, keep, drop=FALSE])
    if(identical(cp[["assay"]], "areaNorm"))
        totalCounts <- totalCounts * cold$areaSf
    ct <- cor.test(iggGeo, totalCounts, method="spearman", exact=FALSE)
    ## 2026-12-10, Shiva: optional colour groups from the YAML
    ## (iggTotalGroups, e.g. AT8 status x layer for the tangle cohort, as in
    ## Fig 3E); otherwise colour by groupCol.
    plotGrp <- grp
    groupColors <- NULL
    if(!is.null(cp[["iggTotalGroups"]])){
        gDefs <- cp[["iggTotalGroups"]]
        hits <- sapply(gDefs, function(g){
            conds <- g[setdiff(names(g), "color")]
            miss <- setdiff(names(conds), colnames(cold))
            if(length(miss) > 0)
                stop("[", task, "] iggTotalGroups: column(s) ", paste(miss, collapse=", "),
                     " not in colData.")
            Reduce(`&`, lapply(names(conds), function(cl)
                as.character(cold[[cl]]) %in% as.character(conds[[cl]])))
        })
        hits <- matrix(hits, nrow=nrow(cold), dimnames=list(rownames(cold), names(gDefs)))
        nHit <- rowSums(hits)
        if(any(nHit != 1))
            stop("[", task, "] iggTotalGroups: ", sum(nHit == 0), " AOIs in no group and ",
                 sum(nHit > 1), " in more than one; each AOI must be in exactly one.")
        plotGrp <- factor(colnames(hits)[max.col(hits)], levels=names(gDefs))
        groupColors <- setNames(sapply(gDefs, `[[`, "color"), names(gDefs))
        log_info("[{task}] {cohort}: igg_vs_total colours: ",
                 paste(names(table(plotGrp)), table(plotGrp), sep="=", collapse=", "))
    }
    pT <- ggplot(data.frame(igg=iggGeo, total=totalCounts, group=plotGrp),
                 aes(x=igg, y=total, color=group)) +
        geom_point(size=1.8, alpha=0.8) + scale_x_log10() + scale_y_log10() +
        { if(!is.null(groupColors)) scale_color_manual(name=NULL, values=groupColors) } +
        labs(title=paste0("IgG geomean vs total target counts (", cohort, ")"),
             subtitle=paste0("Spearman rho = ", round(ct$estimate, 3),
                             ", p = ", signif(ct$p.value, 3)),
             x=paste0("IgG geometric mean (", cp[["assay"]], ")"),
             y=paste0("Total target counts (", cp[["assay"]], ")")) +
        theme_bw(base_size=11) + theme(plot.title=element_text(face="bold"))
    ggsave(file.path(savePath, "igg_vs_total.png"), plot=pT, width=6.5, height=5, dpi=300)

    ## 7. Recommendation.
    areaCv <- sd(cold$AOISurfaceArea) / mean(cold$AOISurfaceArea)
    areaHolds <- areaCv >= cp[["areaCvMin"]]
    hkUnstable <- kwDf$probe[kwDf$type == "HK" & kwDf$differsAcrossGroups]
    hkHolds <- length(hkUnstable) == 0
    iggUnstable <- kwDf$probe[kwDf$type == "IgG" & kwDf$usedForBackground &
                              kwDf$differsAcrossGroups]
    iggHolds <- length(iggUnstable) == 0 &&
        unname(ct$estimate) >= cp[["iggTotalRhoMin"]]
    recommended <- if(areaHolds) "Area" else if(hkHolds) "HK" else
        if(iggHolds) "NegNorm" else "Raw"
    recDf <- data.frame(cohort=cohort,
        areaCv=round(areaCv, 3), areaHolds=areaHolds,
        hkDifferingAcrossGroups=paste(hkUnstable, collapse="; "), hkHolds=hkHolds,
        usedIggDifferingAcrossGroups=paste(iggUnstable, collapse="; "),
        iggVsTotalRho=round(unname(ct$estimate), 3), negNormHolds=iggHolds,
        recommended=recommended, chosenMethod=cp[["chosenMethod"]],
        agree=identical(recommended, cp[["chosenMethod"]]))
    write.csv(recDf, file.path(savePath, "recommendation.csv"), row.names=FALSE)
    log_info("[{task}] {cohort}: area CV={round(areaCv, 3)}; HK differing: ",
             "{if(hkHolds) 'none' else paste(hkUnstable, collapse=', ')}; used IgG ",
             "differing: {if(length(iggUnstable)) paste(iggUnstable, collapse=', ') else 'none'}; ",
             "IgG~total rho={round(ct$estimate, 3)} -> recommended {recommended}, ",
             "chosen {cp[['chosenMethod']]}")
    if(!recDf$agree)
        log_warn("[{task}] {cohort}: recommended method ({recommended}) differs ",
                 "from chosenMethod ({cp[['chosenMethod']]}).")
}

print(paste0("The ", task, " task took:"))
print(Sys.time()-starTime)
