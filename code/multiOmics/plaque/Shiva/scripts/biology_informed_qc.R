## Shiva wrote this script for the task bioInfQc: biology-informed AOI QC.
## 2026-12-08
##
## Idea (agreed with Hannah, 2026-12-07): a ROI drawn on a pathology stain
## (e.g. 6E10 for plaques) is only trusted if the pathology target measured by
## GeoMx (e.g. Amyloid-Beta 1-42) is higher in its disease AOIs than in the
## control AOIs of the same case. Per case:
##   two-sided Welch t-test of the target, expected-high group vs reference
##   group, on Area-normalized pass-1 data; p-values adjusted across cases.
##   A case passes only if p_adj < alpha AND the mean is higher in the
##   expected-high group. For a failed case, all of its AOIs whose group is in
##   dropIfFail are excluded (e.g. all three segments of its plaque ROIs);
##   its control AOIs stay.
##
## Expects in the environment (set by runall.R): exCon, task, taskParams.
## Input: <experimentPath>/<inputTask>/<cohort>/normSe.rds (proteinPass1).
## Output per cohort, in <experimentPath>/bioInfQc/<cohort>/:
##   aoi_exclusions.csv  AOIs to drop (column Samples), read by proteinPass2.
##   case_tests.csv      per-case test results, for human review.
##   target_by_case.png  target by case and group, every AOI (boxplots).
##   target_by_case_bars.png  the same as in the paper (Fig 4C), if barPlot is set.
## A cohort whose params are NULL is not tested and gets an empty exclusion list.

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

## colData of every AOI, so exclusions also cover AOIs that pass-1 AOI QC
## removed (pass 2 starts again from the full cohort).
mae <- readRDS(file.path(exCon$datasetPath, "mae", "mae.rds"))
allCold <- as.data.frame(colData(mae[["Protein"]]))
allCold$Samples <- rownames(allCold)

emptyExclusions <- data.frame(Samples=character(), case=character(),
                              group=character(), reason=character())

for(cohort in cohortNames){
    log_info("[{task}] ===== Cohort: {cohort} =====")
    savePath <- file.path(taskPath, cohort)
    dir.create(savePath, recursive=TRUE, showWarnings=FALSE)
    exclFile <- file.path(savePath, "aoi_exclusions.csv")

    if(is.null(taskParams[[cohort]])){
        write.csv(emptyExclusions, exclFile, row.names=FALSE)
        log_info("[{task}] {cohort}: no biology-informed QC configured; ",
                 "wrote an empty exclusion list")
        next
    }
    cp <- modifyList(sharedParams, taskParams[[cohort]])
    target <- cp[["target"]]
    caseCol <- cp[["caseCol"]]
    groupCol <- cp[["groupCol"]]
    hiGroup <- cp[["test"]][[1]]
    refGroup <- cp[["test"]][[2]]
    pAdjust <- if(is.null(cp[["pAdjust"]])) "bonferroni" else cp[["pAdjust"]]
    alpha <- if(is.null(cp[["alpha"]])) 0.05 else cp[["alpha"]]

    normFile <- file.path(exCon$experimentPath, inputTask, cohort, "normSe.rds")
    if(!file.exists(normFile))
        stop("[", task, "] ", normFile, " not found. Run task '", inputTask,
             "' before ", task, " in the same experiment.")
    normSe <- readRDS(normFile)
    if(!cp[["assay"]] %in% assayNames(normSe))
        stop("[", task, "] assay '", cp[["assay"]], "' not in ", normFile)
    if(!target %in% rownames(normSe))
        stop("[", task, "] target '", target, "' not in ", normFile,
             " (misspelled, or removed by the LOQ filter?)")
    cold <- as.data.frame(colData(normSe))
    for(col1 in c(caseCol, groupCol))
        if(!col1 %in% colnames(cold))
            stop("[", task, "] column '", col1, "' not in colData.")

    ## 1. Per-case Welch t-test of the target.
    x <- assay(normSe, cp[["assay"]])[target, rownames(cold)]
    cases <- sort(unique(as.character(cold[[caseCol]])))
    tests <- do.call(rbind, lapply(cases, function(cs){
        inCase <- cold[[caseCol]] %in% cs
        a <- x[inCase & cold[[groupCol]] %in% hiGroup]
        b <- x[inCase & cold[[groupCol]] %in% refGroup]
        out <- data.frame(case=cs, nHigh=length(a), nRef=length(b),
                          meanHigh=mean(a), meanRef=mean(b),
                          diff=mean(a) - mean(b), t=NA_real_, df=NA_real_,
                          p=NA_real_)
        if(length(a) >= 2 && length(b) >= 2){
            tt <- t.test(a, b, var.equal=FALSE, alternative="two.sided")
            out$t <- unname(tt$statistic)
            out$df <- unname(tt$parameter)
            out$p <- tt$p.value
        }
        out
    }))
    tests$pAdj <- p.adjust(tests$p, method=pAdjust)
    tests$pass <- !is.na(tests$pAdj) & tests$pAdj < alpha & tests$diff > 0
    tests$note <- ifelse(is.na(tests$p),
                         "fewer than 2 AOIs in a group: cannot confirm, treated as fail",
                  ifelse(tests$pass, "pass",
                  ifelse(tests$diff <= 0, paste0("not higher in ", hiGroup),
                         paste0("p_adj >= ", alpha))))
    tests <- cbind(target=target, assay=cp[["assay"]], high=hiGroup,
                   reference=refGroup, tests)
    write.csv(tests, file.path(savePath, "case_tests.csv"), row.names=FALSE)
    for(i in seq_len(nrow(tests)))
        log_info("[{task}] {cohort} | {tests$case[i]}: n={tests$nHigh[i]} vs ",
                 "{tests$nRef[i]}, diff={round(tests$diff[i], 3)}, ",
                 "p_adj={signif(tests$pAdj[i], 3)} -> {tests$note[i]}")

    ## 2. Exclusions: the dropIfFail AOIs of every failed case, taken from the
    ## whole cohort (pass-1 kept AOIs + AOIs pass-1 QC flagged).
    failCases <- tests$case[!tests$pass]
    cohortSamples <- union(colnames(normSe),
                           metadata(normSe)$normDiagnostics$flaggedAois)
    cohortCold <- allCold[allCold$Samples %in% cohortSamples, , drop=FALSE]
    drop <- cohortCold[[caseCol]] %in% failCases &
        cohortCold[[groupCol]] %in% cp[["dropIfFail"]]
    exclDf <- data.frame(Samples=cohortCold$Samples[drop],
        case=cohortCold[[caseCol]][drop], group=cohortCold[[groupCol]][drop])
    exclDf$reason <- paste0(target, " ", tests$note[match(exclDf$case, tests$case)],
                            " (", caseCol, "=", exclDf$case, ", p_adj=",
                            signif(tests$pAdj[match(exclDf$case, tests$case)], 3), ")")
    if(nrow(exclDf) == 0) exclDf <- emptyExclusions

    ## 3. Optional reviewed override replaces the automatic list.
    if(!is.null(cp[["overrideExclusions"]])){
        overrideFile <- file.path(exCon$datasetPath, cp[["overrideExclusions"]])
        if(!file.exists(overrideFile))
            stop("[", task, "] overrideExclusions file not found: ", overrideFile)
        ov <- read.csv(overrideFile, stringsAsFactors=FALSE, check.names=FALSE)
        if(!"Samples" %in% colnames(ov))
            stop("[", task, "] ", overrideFile, " must have a 'Samples' column.")
        write.csv(exclDf, file.path(savePath, "aoi_exclusions_automatic.csv"),
                  row.names=FALSE)
        log_warn("[{task}] {cohort}: using overrideExclusions ({nrow(ov)} AOIs) ",
                 "instead of the automatic list ({nrow(exclDf)} AOIs)")
        exclDf <- data.frame(Samples=ov$Samples,
            case=cohortCold[[caseCol]][match(ov$Samples, cohortCold$Samples)],
            group=cohortCold[[groupCol]][match(ov$Samples, cohortCold$Samples)],
            reason=paste0("manual override: ", cp[["overrideExclusions"]]))
    }
    write.csv(exclDf, exclFile, row.names=FALSE)
    log_info("[{task}] {cohort}: failed cases: ",
             if(length(failCases)) paste(failCases, collapse=", ") else "none",
             " | {nrow(exclDf)} AOIs excluded -> {exclFile}")

    ## 4. Plot: target by case and group (Fig 4C).
    plotDf <- data.frame(case=cold[[caseCol]], group=cold[[groupCol]], value=x)
    plotDf <- plotDf[plotDf$group %in% c(hiGroup, refGroup), ]
    plotDf$group <- factor(plotDf$group, levels=c(refGroup, hiGroup))
    labDf <- data.frame(case=tests$case,
        label=paste0("p_adj=", signif(tests$pAdj, 2),
                     ifelse(tests$pass, "", "\nexcluded")),
        y=max(plotDf$value, na.rm=TRUE) * 1.08)
    p1 <- ggplot(plotDf, aes(x=group, y=value, fill=group)) +
        geom_boxplot(outlier.shape=NA, alpha=0.6, width=0.6) +
        geom_jitter(width=0.15, size=1.3, alpha=0.8) +
        geom_text(data=labDf, aes(x=1.5, y=y, label=label), inherit.aes=FALSE,
                  size=3) +
        facet_wrap(~case, nrow=1) +
        scale_fill_manual(values=setNames(c("grey70", "#B73F42"),
                                          c(refGroup, hiGroup))) +
        labs(title=paste0(target, ": ", hiGroup, " vs ", refGroup, " per ", caseCol),
             x=NULL, y=cp[["assay"]]) +
        theme_bw(base_size=11) +
        theme(plot.title=element_text(face="bold"), legend.position="none")
    ggsave(file.path(savePath, "target_by_case.png"), plot=p1,
           width=2.2 * length(cases) + 1, height=4.5, dpi=300)

    ## 2026-12-10, Shiva: Fig 4C as in the paper: horizontal bars, mean +/-
    ## SEM of the target per case and group, cases top to bottom in
    ## barPlot$caseOrder, adjusted p (same as case_tests.csv) for passing cases.
    bp <- cp[["barPlot"]]
    if(!is.null(bp)){
        caseOrder <- intersect(unlist(bp$caseOrder), unique(plotDf$case))
        grpLab <- unlist(bp$groupLabels)[c(hiGroup, refGroup)]
        barDf <- do.call(rbind, lapply(split(plotDf, list(plotDf$case, plotDf$group), drop=TRUE),
            function(d) data.frame(case=d$case[1], group=as.character(d$group[1]),
                                   mean=mean(d$value, na.rm=TRUE),
                                   sem=sd(d$value, na.rm=TRUE) / sqrt(sum(!is.na(d$value))))))
        barDf <- barDf[barDf$case %in% caseOrder, ]
        barDf$fillKey <- paste(barDf$case, barDf$group)
        fillCols <- unlist(lapply(caseOrder, function(cs)
            setNames(unlist(bp$colors[[cs]]), paste(cs, c(hiGroup, refGroup)))))
        darker <- function(cl) { m <- grDevices::col2rgb(cl) * 0.7
            grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue=255) }
        barDf$case <- factor(barDf$case, levels=caseOrder)
        barDf$group <- factor(grpLab[barDf$group], levels=rev(grpLab))   ## plaque on top
        pFmt <- function(p) ifelse(p < 1e-4, "< 0.0001",
                            ifelse(p < 1e-3, format(signif(p, 1), scientific=FALSE),
                                   format(round(p, 3), nsmall=3)))
        tops <- tapply(barDf$mean + barDf$sem, barDf$case, max)
        pDf <- tests[tests$pass & tests$case %in% caseOrder, ]
        pDf <- data.frame(case=factor(pDf$case, levels=caseOrder),
                          x=tops[pDf$case] + 0.6, label=pFmt(pDf$pAdj))
        xMax <- ceiling(max(c(tops, 0), na.rm=TRUE) / 5) * 5
        pBar <- ggplot(barDf, aes(x=mean, y=group)) +
            geom_col(aes(fill=fillKey), width=0.75) +
            geom_errorbar(aes(xmin=mean, xmax=mean + sem, color=fillKey),
                          width=0.35, orientation="y") +
            { if(nrow(pDf) > 0) list(
                geom_segment(data=pDf, aes(x=x, xend=x, y=0.6, yend=2.4),
                             inherit.aes=FALSE),
                geom_text(data=pDf, aes(x=x + 0.25, y=1.5, label=label),
                          inherit.aes=FALSE, hjust=0, size=3.6)) } +
            facet_grid(case ~ ., switch="y") +
            scale_fill_manual(values=fillCols) +
            scale_color_manual(values=darker(fillCols) |> setNames(names(fillCols))) +
            scale_x_continuous(limits=c(0, xMax), breaks=seq(0, xMax, 5),
                               expand=expansion(mult=c(0, 0.02))) +
            labs(x=bp$xLabel, y=NULL) +
            theme_classic(base_size=12) +
            theme(legend.position="none", strip.placement="outside",
                  strip.background=element_blank(),
                  strip.text.y.left=element_text(angle=0, size=12),
                  axis.text=element_text(color="black"),
                  panel.spacing=unit(0.3, "lines"))
        ggsave(file.path(savePath, "target_by_case_bars.png"), plot=pBar,
               width=6.5, height=4.2, dpi=600)
    }
}

print(paste0("The ", task, " task took:"))
print(Sys.time()-starTime)
