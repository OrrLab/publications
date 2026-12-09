##Shiva wrote this script to generate heatmaps for Victoria based on proteins
##from paper: Liddelow, Shane A., et al. "Neurotoxic reactive astrocytes are
##induced by activated microglia." Nature 541.7638 (2017): 481-487.
##2026-04-01

## Timing:
starTime <- Sys.time()
print("The astrocyte heatmap started at:")
print(starTime)

mouseGenes <- taskParams[["prNames"]]
print(mouseGenes)
mouseGenes2 <- gsub("\\.", "-", mouseGenes)

gp <- gorth(query=mouseGenes2,
  source_organism="mmusculus",
  target_organism="hsapiens")
print(dim(gp))

wtaDataPath <- file.path(exCon$datasetPath, "WTA")
targCtr <- get(load(file.path(wtaDataPath, "Center", "targets.RData"))) 
logCtr <- get(load(file.path(wtaDataPath, "Center", "normLogExp.RData")))
targRing <- get(load(file.path(wtaDataPath, "Ring", "targets.RData")))
logRing <- get(load(file.path(wtaDataPath, "Ring", "normLogExp.RData")))

humanGenes <- unique(gp$ortholog_name)
humanGenes <- humanGenes[humanGenes != "N/A" & !is.na(humanGenes)]
log_info("Human orthologs found:", length(humanGenes))

##Subset each matrix to human genes present 
cleanRownames <- function(mat){
    rn <- rownames(mat)
    rn_clean <- sub("_\\d+$", "", rn)   # removes _01, _02, etc.
    return(rn_clean)
}

ctrClean  <- cleanRownames(logCtr)
ringClean <- cleanRownames(logRing)

## Build lookup: clean name → original rowname
ctrLookup  <- setNames(rownames(logCtr),  ctrClean)
ringLookup <- setNames(rownames(logRing), ringClean)
intRing <- intersect(humanGenes, names(ringLookup))
## ── Heatmap: intRing genes, Ring1 + Ring2 columns ────────────────────────────
## Requires: intRing, logRing, targRing, ringLookup, colPalette, diseaseColors
## (all available from ast_vis.R + de_WTA.R context)

library(ComplexHeatmap)
library(circlize)

## 1. Expression matrix: intRing genes × ring1+ring2 samples
ringConds  <- c("HC2", "HP2", "HC3", "HP3")
keepCols   <- rownames(targRing)[targRing$Condition %in% ringConds]
keepCols   <- intersect(keepCols, colnames(logRing))

origRows   <- ringLookup[intRing]               ## original rownames in logRing
heatMat    <- logRing[origRows, keepCols, drop = FALSE]
rownames(heatMat) <- intRing                    ## use clean gene names

## 2. Column metadata
colMeta  <- targRing[colnames(heatMat), c("Disease", "Condition"), drop = FALSE]

## Map Condition → Ring label for annotation + split
ringLabel <- ifelse(colMeta$Condition %in% c("HC2", "HP2"), "Ring1", "Ring2")
ringLabel <- factor(ringLabel, levels = c("Ring1", "Ring2"))

condColors <- c("HC2" = "#999999", "HP2" = "#E41A1C",
                "HC3" = "#999999", "HP3" = "#E41A1C")

ringColors <- c("Ring1" = "#4393c3", "Ring2" = "#d6604d")

## 3. Top annotation: Disease + Condition + Ring
colAnno <- HeatmapAnnotation(
    Ring      = ringLabel,
    Disease   = colMeta$Disease,
    Condition = colMeta$Condition,
    col = list(
        Ring      = ringColors,
        Disease   = diseaseColors,
        Condition = condColors
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_legend_param = list(
        Ring      = list(title_gp = gpar(fontsize = 9, fontface = "bold")),
        Disease   = list(title_gp = gpar(fontsize = 9, fontface = "bold")),
        Condition = list(title_gp = gpar(fontsize = 9, fontface = "bold"))
    )
)

## 4. Color scale
minVal <- min(heatMat, na.rm = TRUE)
midVal <- median(heatMat, na.rm = TRUE)
maxVal <- max(heatMat, na.rm = TRUE)

heatCol <- colorRamp2(
    c(minVal, midVal, maxVal),
    c("#2c5a73", "#f7f7f7", "#c73b3b")
)

## 5. Draw heatmap
ht <- Heatmap(
    heatMat,
    name               = "log2\n(norm)",
    col                = heatCol,
    top_annotation     = colAnno,
    column_split       = ringLabel,            ## splits into Ring1 | Ring2
    cluster_column_slices = FALSE,
    cluster_columns    = FALSE,                 ## cluster within each ring
    cluster_rows       = FALSE,
    show_column_names  = FALSE,
    row_names_gp       = gpar(fontsize = 7),
    column_title_gp    = gpar(fontsize = 11, fontface = "bold"),
    border             = TRUE,
    heatmap_legend_param = list(
        title_gp  = gpar(fontsize = 9, fontface = "bold"),
        labels_gp = gpar(fontsize = 8),
        legend_height = unit(3, "cm")))

## 6. Save
fname <- "heatmap_astrocyte_genes"
png(file.path(savePath, paste0(fname, ".png")),
    width = 12, height = max(6, length(intRing) * 0.18),  ## scales with gene count
    units = "in", res = 300)
draw(ht, merge_legend = TRUE)
dev.off()
log_info("Saved: ", fname, ".png  (", length(intRing), " genes × ", ncol(heatMat), " samples)")
