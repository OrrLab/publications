## Shiva wrote this script to perform normalization on WTA GeoMx dataset of
## plaques.
## 2026-03-16
## 2026-12-08: pipeline mode for experiment 2026-12-08_reproduce_Sun
## (taskParams$inputTask set). runall.R sources this script once per segment
## (`segment` = "Center" or "Ring"); input is <experimentPath>/<inputTask>/<segment>/
## and every output (plots, q3Exp, normLogExp, q3normFactors) goes to
## <experimentPath>/<task>/<segment>/. Without inputTask the script behaves as
## before (paramsCom$normOn, data folder).
## Timing:
starTime <- Sys.time()
print("The normalization started at:")
print(starTime)

log_info("Normalization analysis on WTA GeoMx data...")

## Legacy mode (Shiva, 2026-12-09): the non-pipeline branches below serve experiments
## from before 2026-12 and read files not shipped with the paper; the paper's
## experiment (2026-12-08_reproduce_Sun, run by reproduce_pipeline.R) never uses them.
pipelineMode <- !is.null(taskParams$inputTask)
normOn <- if(pipelineMode) segment else paramsCom$normOn
if(pipelineMode){
    inputPath <- file.path(exCon$experimentPath, taskParams$inputTask, normOn)
    dataSavePath <- file.path(exCon$experimentPath, task, normOn)
    dir.create(dataSavePath, recursive=TRUE, showWarnings=FALSE)
}else{
    wtaDataPath <- file.path(exCon$datasetPath, "WTA")
    dataSavePath <- file.path(wtaDataPath, paramsCom$normOn)
    dir.create(dataSavePath, showWarnings=FALSE)
    inputPath <- dataSavePath
}

load(file.path(inputPath, "wtaExpr.RData"), verbose=TRUE) ##logExp
load(file.path(inputPath, "targets.RData"), verbose=TRUE) ##targets


colPalette <- paramsCom$colPalette
diseaseColors <- c("NDC"=colPalette$orange,  ##peach
  "AD"=colPalette$red,  ##muted red
  "DLB"=colPalette$blue,  ##blue-gray
  "ALS"=colPalette$green,
  "ADwNP"=colPalette$red,
  "CTRL"=colPalette$orange)   ##soft green
diseasePal <- c(NDC="#2166ac", AD="#b2182b", DLB="#67a9cf", ALS="#ef8a62")

##7770_A8_3_Center / 7716_A9_1_ring1
wtaExpr <- wtaExpr[, grep(normOn, colnames(wtaExpr), ignore.case=TRUE)]
targets <- targets[colnames(wtaExpr),]
print(dim(wtaExpr))
print(dim(targets))
savePath <- if(pipelineMode) dataSavePath else
            file.path(exCon$experimentPath, tasks, paramsCom$normOn)
dir.create(savePath, showWarning=FALSE, recursive=TRUE)

negPrb <- grep("NegProbe", rownames(wtaExpr),
               value=TRUE)
log_info("Number of negative probes:", length(negPrb))

##Separate into two matrices
wtaExpr <- as.matrix(wtaExpr)
negMat <- wtaExpr[negPrb, , drop = FALSE]
geneMat <- wtaExpr[setdiff(rownames(wtaExpr), negPrb), , drop = FALSE]

cat("Gene matrix:", nrow(geneMat), "genes ×", ncol(geneMat), "ROIs\n")
cat("Neg probe matrix:", nrow(negMat), "probes ×", ncol(negMat), "ROIs\n")

stopifnot(all(colnames(wtaExpr) == rownames(targets)))

libSizes <- colSums(wtaExpr)
print(summary(libSizes))

libDf <- data.frame(libSize=sort(libSizes),
    index=seq_along(libSizes),
    Segment= targets[names(sort(libSizes)), "Segment"],
    Condition= targets[names(sort(libSizes)), "Condition"]) %>%
    mutate(Segment = recode(Segment,
                            "ring1" = "Ring1",
                            "ring2" = "Ring2"))
p_lib <- ggplot(libDf, aes(x = index, y = libSize, color = Segment)) +
    geom_point(size=1, alpha = 0.85) + scale_color_manual(values = c(
    "Center" = "#E69F00",
    "Ring1"  = "#4A9B7F",  
    "Ring2"  = "#2E6E7E" )) +
    scale_y_continuous(labels = scales::comma,
        breaks = scales::pretty_breaks(n = 6)) +
    labs(x= "AOI (sorted by library size)",
        y= "Library size (total counts)",
        color= "Segment") +
    theme_classic(base_size = 12) +
    theme(axis.line        = element_line(colour = "grey40"),
        axis.ticks= element_line(colour = "grey40"),
        legend.position  = "right",
        legend.key.size  = unit(0.4, "cm"),
        plot.title= element_blank())   ## no title for manuscript panel

ggsave(file.path(savePath, "libSizes_pub.png"),
       plot = p_lib, width=4, height=4, dpi = 300)

detectRate <- apply(wtaExpr, 2, function(x) mean(as.numeric(x) > 1))
print(summary(detectRate))

##Negative probe across ROIs
png(file.path(savePath, "negProbe_boxplot.png"), width=5*480,
    height=4*480, res=200)
boxplot(log2(negMat + 1), outline = FALSE, las = 2,
        main="Negative probe counts across AOIs",
        ylab="log2(count + 1)")
dev.off()

geoMean <- function(x) exp(mean(log(pmax(x, 1)), na.rm = TRUE))
geoSD   <- function(x) exp(sd(log(pmax(x, 1)), na.rm = TRUE))

negGeoMean <- apply(negMat, 2, geoMean)
negGeoSD   <- apply(negMat, 2, geoSD)

## GeoMx-style LOQ
loq <- negGeoMean * (negGeoSD ^ 2)

if(identical(normOn, "Center")){
    ##minimal count threshold (≥2) to ensure that only genes with meaningful expression above noise are retained
    loqFloor <- if(!is.null(taskParams$centerLoqFloor)) taskParams$centerLoqFloor else 3
    detectedMat <- sweep(geneMat, 2, pmax(loq, loqFloor), FUN = ">")
    ##if LOQ is below 2, require at least 2 counts
    ##if LOQ is above 2, use the ROI-specific LOQ
}else{
    detectedMat <- sweep(geneMat, 2, loq, FUN = ">")
}
minRois <- ceiling(taskParams$minRoi * ncol(geneMat))
keepGenes <- rowSums(detectedMat, na.rm = TRUE) >= minRois
geneMatFilt <- geneMat[keepGenes, , drop = FALSE]
log_info("Minimum AOIs required above LOQ: ", minRois)
log_info("Genes kept after LOQ filtering: ", sum(keepGenes))
log_info("Genes removed after LOQ filtering: ", sum(!keepGenes))

png(file.path(savePath, "loq_sorted.png"), width=4*480, height=4*480,
    res=200)
plot(sort(loq), ylab="LOQ", main="Sorted AOI-specific LOQ")
dev.off()

colAnno <- HeatmapAnnotation(Segment=targets$Segment,
  Condition=targets$Condition,
  col=list(Segment=c("Center" = "#E69F00", "ring1" = "#56B4E9", "ring2" = "#009E73"),
    Condition=c("HC1"="#999999","HP1"="#E41A1C",
                  "HC2"="#999999","HP2"="#E41A1C",
                "HC3"="#999999","HP3"="#E41A1C")))
png(file.path(savePath, "negProbe_heatmap.png"),
    width=1000, height = 1000, res=250)

hneg <- Heatmap(log2(negMat + 1), top_annotation=colAnno,
  cluster_rows=FALSE, cluster_columns=FALSE,
  show_row_names=FALSE, show_column_names=FALSE,
  row_title="Negative probes", column_title="AOIs",
  heatmap_legend_param=list(legend_height = unit(4, "cm")))
print(hneg)

dev.off()
## Q1 normalization
q1Vals <- apply(geneMatFilt, 2, function(x) unname(quantile(x, 0.25, na.rm = TRUE)))
q1Ref  <- exp(mean(log(q1Vals), na.rm = TRUE))
q1NormFactors <- q1Ref / q1Vals
geneMatQ1 <- sweep(geneMatFilt, 2, q1NormFactors, "*")


##Q3
q3Vals <- apply(geneMatFilt, 2,
                function(x) unname(quantile(x, 0.75, na.rm=TRUE)))
q3Ref  <- exp(mean(log(q3Vals), na.rm = TRUE))
q3normFactors <- q3Ref / q3Vals
q3Exp <- sweep(geneMatFilt, 2, q3normFactors, "*")
normLogExp <- log2(q3Exp+1)



save(q3Exp, file=file.path(dataSavePath, "q3Exp.RData"))
write.csv(q3Exp, file=file.path(dataSavePath, "q3Exp.csv"))
save(normLogExp, file=file.path(dataSavePath, "normLogExp.RData"))
save(q3normFactors, file=file.path(dataSavePath, "q3normFactors.RData"))


##Q1 vs Q3
png(file.path(savePath, "q1_q3_before_after_boxplot.png"),
    width = 10*480, height = 4*480, res = 200)
par(mfrow = c(1, 3))
boxplot(log2(geneMatFilt + 1), outline = FALSE, las = 2,
        main="Before normalization", ylab = "log2(count + 1)")
boxplot(log(geneMatQ1+1), outline=FALSE, las=2,
        main="After Q1 normalization", ylab = "log2(norm + 1)")
boxplot(log(q3Exp+1), outline = FALSE, las=2,
        main="After Q3 normalization", ylab="log2(norm + 1)")
dev.off()
## 2026-12-10, Shiva: removed par(mfrow = c(1, 1)) here. Called after
## dev.off() it opened a new default device (Rplots.pdf) that stayed open for
## the later tasks and moved the volcano labels in deWta. A new png() device
## starts with mfrow = c(1, 1) anyway.

##Detection rate
geneDetectRate <- rowMeans(detectedMat)
detDf <- data.frame(detRate = geneDetectRate)
threshold <- taskParams$minRoi
##Count genes above/below threshold for annotation
n_kept    <- sum(geneDetectRate >= threshold)
n_removed <- sum(geneDetectRate < threshold)
p_det <- ggplot(detDf, aes(x = detRate)) +
    geom_histogram(bins=50, fill="grey70", colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = threshold,
               colour = "#d6604d", linewidth = 0.7, linetype = "solid") +
    annotate("text", x=threshold + 0.02,
             y= Inf, label = paste0("Threshold = ", threshold,
                            "\n", n_kept, " genes retained"),
             hjust=0, vjust=1.4,
             size=3.2, colour = "#d6604d") +
    scale_x_continuous(breaks = seq(0, 1, 0.2),
                       labels = scales::percent_format(accuracy = 1)) +
    scale_y_continuous(labels = scales::comma,
                       breaks = scales::pretty_breaks(n = 5)) +
    labs(x = "Fraction of AOIs above LOQ",
        y = "Number of genes") +theme_classic(base_size = 12) +
    theme(axis.line  = element_line(colour = "grey40"),
        axis.ticks = element_line(colour = "grey40"),
        plot.title = element_blank())

ggsave(file.path(savePath, "gene_detection_rate_pub.png"),
       plot = p_det, width = 5, height = 3.5, dpi = 300)

##Q3 before and after
png(file.path(savePath, "q3_before_after.png"), width=8*480,
    height=4*480, res=200)
par(mfrow = c(1, 2))
boxplot(log2(geneMatFilt + 1), outline=FALSE, las=2,
        main = "Before Q3", ylab = "log2(count + 1)")
boxplot(log2(q3Exp + 1), outline=FALSE, las=2,
        main="After Q3", ylab="log2(Q3-normalized + 1)")
dev.off()
graphics.off()

##PCA
pcaBefore <- prcomp(t(log2(geneMatFilt + 1)), scale.=TRUE)
pcaAfter  <- prcomp(t(log2(q3Exp + 1)), scale.=TRUE)

png(file.path(savePath, "pca_before_after_q3.png"), width=8*480,
    height=4*480, res=200)
par(mfrow = c(1, 2))
plot(pcaBefore$x[,1], pcaBefore$x[,2], pch = 19,
     main = "PCA before Q3", xlab = "PC1", ylab = "PC2")
plot(pcaAfter$x[,1], pcaAfter$x[,2], pch = 19,
     main = "PCA after Q3", xlab = "PC1", ylab = "PC2")
dev.off()


varExpAfter <- round(summary(pcaAfter)$importance[2, 1:2] * 100, 1)

pcaDf <- data.frame(PC1= pcaAfter$x[, 1], PC2= pcaAfter$x[, 2],
    Disease=targets[colnames(q3Exp), "Disease"],
    Condition=targets[colnames(q3Exp), "Condition"]) %>%
    mutate(Disease = ifelse(Disease == "ADwNP", "AD", Disease)) %>%
    mutate(Disease = ifelse(Disease == "CTRL", "NDC", Disease))

gg1 <- ggplot(pcaDf, aes(x=PC1, y=PC2, color=Disease)) +
    geom_point(size=2.5) +
    scale_color_manual(values=diseasePal) +
    theme_classic(base_size = 14) +
    labs(x= paste0("PC1 (", varExpAfter[1], "%)"),
         y= paste0("PC2 (", varExpAfter[2], "%)"), color= "Disease")

ggsave(file.path(savePath, "PCA_after_Q3_by_Disease.png"),
       plot = gg1, width = 5, height = 5, dpi = 500)
