## Shiva wrote this script to use Limma for WTA DE analysis.
## Make sure task normalizationWta is ran before running this script.
## 2026-03-16.

## Timing:
starTime <- Sys.time()
print("The DE for WTA started at:")
print(starTime)

log_info("DE analysis on WTA GeoMx data...")
## 2026-12-08, Shiva: pipeline mode (experiment 2026-12-08_reproduce_Sun).
## When taskParams$inputTask is set, runall.R sources this script once per
## WTA segment (`segment`): targets come from <targetsTask>/<segment>/ and
## normLogExp from <inputTask>/<segment>/ inside the experiment folder, and
## results go to <experimentPath>/<task>/. Older experiments still read
## datasetPath/WTA/<normOn>.
## Legacy mode (Shiva, 2026-12-09): the non-pipeline branches below serve experiments
## from before 2026-12 and read files not shipped with the paper; the paper's
## experiment (2026-12-08_reproduce_Sun, run by reproduce_pipeline.R) never uses them.
pipelineMode <- !is.null(taskParams$inputTask)
if(pipelineMode) {
    load(file.path(exCon$experimentPath, taskParams$targetsTask, segment,
                   "targets.RData"), verbose=TRUE)
    load(file.path(exCon$experimentPath, taskParams$inputTask, segment,
                   "normLogExp.RData"), verbose=TRUE) ##normLogExp
} else {
    wtaDataPath <- file.path(exCon$datasetPath, "WTA")
    load(file.path(wtaDataPath, paramsCom$normOn, "targets.RData"), verbose=TRUE)
    load(file.path(wtaDataPath, paramsCom$normOn, "normLogExp.RData"),
         verbose=TRUE) ##normLogExp
}


legends <- taskParams$legends
batch <- taskParams$batch
confounds <- taskParams$confounds
mainVar <- taskParams$mainVar
savePath <- file.path(exCon$experimentPath, if(pipelineMode) task else tasks,
                      paste0("batch=", as.character(batch),
                             "_","confounding=", as.character(confounds)))
dir.create(savePath, showWarnings=FALSE, recursive=TRUE)
conditions <- taskParams$conditions
## Pipeline mode lists every segment level once (Center, ring1, ring2); keep
## only the levels present in this segment's targets.
if(pipelineMode && !is.null(conditions)) {
    conditions <- lapply(setNames(names(conditions), names(conditions)),
        function(c1) intersect(unlist(conditions[[c1]]), targets[[c1]]))
}

if(!is.null(conditions)){
    p1 <- performDEs(target=targets, exprsn=normLogExp, mainVar=mainVar,
                 subsets=conditions, confounds=confounds, ##"Cases",
                 savePath=savePath,
                 batch=batch, pvalue=taskParams$pvThreshold, legends=legends)

}else{
     p1 <- performDE(target=targets, exprsn=normLogExp, mainVar=mainVar,
                 confounds=confounds, ##"Cases",
                 savePath=savePath,
                 batch=batch, pvalue=taskParams$pvThreshold, legends=legends)

}
conditionMap <- list("Center" = c("HC1", "HP1"),
    "ring1"  = c("HC2", "HP2"),
    "ring2"  = c("HC3", "HP3"))
colPalette <- paramsCom$colPalette
diseaseColors <- c("NDC"=colPalette$orange,  ##peach
  "AD"=colPalette$red,  ##muted red
  "DLB"=colPalette$blue,  ##blue-gray
  "ALS"=colPalette$green,
  "ADwNP"=colPalette$red,
  "CTRL"=colPalette$orange)

for(n1 in names(p1)){
    deDat <- p1[[n1]][["de"]][["deRes"]][[1]][["all"]]
    deDat$comparison <- n1
    deDat$logFC <- -deDat$logFC   ## flip: HC3vsHP3 → HP3vsHC3 (plaque vs
    ## control)
    ## 2026-12-10, Shiva: flip t too, so its sign matches logFC in the saved
    ## DE_plaqueVsControl_*.csv (P.Value, adj.P.Val and B do not depend on
    ## the direction).
    deDat$t <- -deDat$t

    top10 <- deDat %>% slice_max(order_by = abs(logFC), n = 10)
    topGenes <- rownames(top10)
    cat("\n===", n1, "— top genes:", paste(topGenes, collapse=", "), "\n")
    
    ## 2. Expression matrix
    thisConds  <- conditionMap[[n1]]
    keepCols   <- rownames(targets)[targets$Condition %in% thisConds]
    keepCols   <- intersect(keepCols, colnames(normLogExp))  # safety check
    heatMat    <- normLogExp[topGenes, keepCols, drop = FALSE]
    
    ## 3. Separate down / upregulated
    fcVec     <- setNames(deDat[topGenes, "logFC"], topGenes)
    downGenes <- names(fcVec[fcVec <  0])
    upGenes   <- names(fcVec[fcVec >= 0])
    geneOrder <- c(downGenes, upGenes)
    heatMat   <- heatMat[geneOrder, , drop = FALSE]
    fcVec     <- fcVec[geneOrder]
    ## 4. Row annotation: logFC bar 
    fcColors <- ifelse(fcVec < 0, "#2166ac", "#d6604d")
    rowAnno  <- rowAnnotation(logFC=anno_barplot(fcVec, gp=gpar(fill=fcColors, col=NA),
            border=FALSE, axis_param=list(gp = gpar(fontsize = 8)),
            width=unit(2, "cm")), annotation_name_gp=gpar(fontsize = 9),
        annotation_name_rot=0)
    
    
    
    ## 5. Column annotation: Disease + Condition 
    colMeta  <- targets[colnames(heatMat), c("Disease", "Condition"),
                        drop=FALSE]
    colSplit <- factor(colMeta$Condition, levels = thisConds)
    
    condColors <- setNames(c("#999999", "#E41A1C"), thisConds)              
    
    colAnno <- HeatmapAnnotation(Disease=colMeta$Disease,
        Condition=colMeta$Condition, col=list(Disease=diseaseColors,
            Condition=condColors), annotation_name_gp=gpar(fontsize = 9),
        annotation_legend_param=list(Disease=list(title_gp=gpar(fontsize=9,
                                                                  fontface="bold")),
        Condition=list(title_gp=gpar(fontsize=9, fontface="bold"))))
    

    minVal <- min(heatMat, na.rm = TRUE)
    midVal <- median(heatMat, na.rm = TRUE)
    maxVal <- max(heatMat, na.rm = TRUE)

    heatCol <- colorRamp2(c(minVal, midVal, maxVal), c("#2c5a73", "#f7f7f7",
                                                       "#c73b3b"))
    ht <- Heatmap(heatMat, name="log2\n(norm)", col = heatCol,
                  column_title_gp=gpar(fontsize = 11, fontface = "bold"),
                  top_annotation=colAnno, column_split= colSplit,
                  cluster_column_slices = FALSE, cluster_columns=FALSE,
                  show_column_names=FALSE, right_annotation=rowAnno,
        cluster_rows=FALSE, row_names_gp=gpar(fontsize=9), border=TRUE,
        heatmap_legend_param=list(title_gp=gpar(fontsize=9, fontface="bold"),
            labels_gp=gpar(fontsize=8),
            legend_height=unit(3, "cm")))
    fname <- paste0("heatmap_top10_", gsub("[^A-Za-z0-9_]", "_", n1))
    
    png(file.path(savePath, paste0(fname, ".png")),
        width = 10, height = 7, units = "in", res = 300)
    draw(ht, merge_legend = TRUE)
    dev.off()

    ## 2026-12-08, Shiva: volcano for Fig 7E (plaque vs control, logFC
    ## already flipped above). Labels the top 10 genes ranked by P.Value;
    ## colour uses nominal p < pvThreshold, as reported in Methods. Same
    ## look as the paper's Fig 7E (no title, grey NS, black dashed line,
    ## italic labels, legend at the bottom).
    top10p <- rownames(deDat)[order(deDat$P.Value)][1:min(10, nrow(deDat))]
    write.csv(deDat[order(deDat$P.Value), ],
              file.path(savePath, paste0("DE_plaqueVsControl_", gsub("[^A-Za-z0-9_]", "_", n1), ".csv")))
    segLabel <- c(Center="plaque center", ring1="plaque ring 1",
                  ring2="plaque ring 2")[n1]
    if(is.na(segLabel)) segLabel <- paste("plaque", n1)
    makeVolcano(tab=deDat, grp1="Plaque", grp2="Control",
                pvThreshold=taskParams$pvThreshold, pvCol="P.Value",
                labelGenes=top10p,
                subtitleText=paste0("WTA ", n1, " | Q3 log2 | random block = ", batch,
                                    " | covariate = ", confounds),
                upColor="#AE3A3C", downColor="#2E5BA0", nsColor="#AAAAAA",
                pointAlpha=1, pointSize=1.6, hlineColor="black",
                showVline=FALSE, showTitle=FALSE, classicAxes=TRUE,
                xLab="Log2FC", yLab=quote(-log[10]("p-value")),
                legendLabels=c(up=paste("Upregulated in", segLabel),
                               down=paste("Downregulated in", segLabel),
                               ns="Not significant"),
                legendOrder=c("down", "ns", "up"), legendPosition="bottom",
                labelFontFace="italic", width=10, height=5.6, dpi=600,
                outFile=file.path(savePath, paste0("volcano_", gsub("[^A-Za-z0-9_]",
                                                   "_", n1), ".png")))
}







print("The DE analysis took:")
print(Sys.time()-starTime)
beep(sound=2)

