## Copied unchanged from BiggSeq 0.8.0 (R/de.complexHeatmap.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva wrote this function to plot a heatmap of de genes with row
#' annotations that user needs.
#' Please first use prepComplexHeatmap to prepare your dataframes to
#' pass to this function.
#' @param widthPng width of final heatmap.
#' @param heightPng height of final heatmap.
#' @param savePath path to save the heatmap.
#' @param de vector of name of de genes/proteins names.
#' @param df a dataframe with rows as sample ids in different
#' replicates (e.g., AOI, cell, ROI, etc) and columns are the
#' clinical information (sex, condition, etc.).
#' @param exprsn expression matrix.
#' @param legends a vector of legends to be included in the
#' heatmap. These should correspond to columns of df.
#' @param rowAnnot1 a list containing a named vector of desired
#' values(e.g. log10(adjusted.p.value)).
#' The name of this list will be used as the title of rowAnnotation.
#' @param rowAnnot2 a list containing a named vector of desired
#' values(PREFERABLY LFC). The name of this list will be used as
#' the title of rowAnnotation.
#' 2022-01-09.
#' @return a complex heatmap.
#'
#' @export
#'
de.complexHeatmap <- function(widthPng=17*480, heightPng=14*480,
                              savePath, de,
                              df, exprsn, legends, rowAnnot1=NULL,
                              rowAnnot2=NULL,
                              doPlot=TRUE, doScale=TRUE){

    if(doPlot){
        log_info("Plotting the heatmaps..")
        png.if(doPng=TRUE, pngFile=file.path(savePath,
                                             'complexHeatmap.png'), res=200,
            width=widthPng, height=heightPng)
        ht <- rowAnnotation(text=anno_text(de,
                                           gp=gpar(fontsize=32)))

        subExp <- exprsn[, rownames(df)]
        subDf <- df[, legends]
        annLegends <- list()
        for(l1 in colnames(subDf)){
            annLegends[[l1]] <- list(title=l1,
                                     grid_width=unit(14, "mm"),
                                     grid_height= unit(1.6, "cm"),
                                     labels_gp=gpar(fontsize=38),
                                     title_gp=gpar(fontsize=40))
        }
        ha1 <-  HeatmapAnnotation(df=subDf,
                                  simple_anno_size=unit(1.4, "cm"),
                                  annotation_legend_param=annLegends,
                                  annotation_name_gp=gpar(fontsize=30),
                                  annotation_name_side="left")

        if(doScale){
        scaledMat <- t(scale(t(subExp[de,
                                      rownames(subDf)])))
        } else{
            scaledMat <- subExp
        }
        dend <- hclust(dist(scaledMat))

        anno_width <- unit(5.3, "cm")

        ht_list <- Heatmap(scaledMat,
                           show_column_names=TRUE, cluster_rows=dend,
                           heatmap_width=unit(50, "cm"),
                           heatmap_height = unit(70, "cm"),
                           name="Expression", cluster_columns=FALSE,
                           heatmap_legend_param=list(title="Expression",
                                                     title_position="leftcenter-rot",
                                                     legend_height=unit(12, "cm"),
                                                     title_gp=gpar(fontsize=48),
                                                     labels_gp=gpar(fontsize=38),
                                                     grid_width=unit(1.2,"cm")),
                           top_annotation=ha1)+ ht

        if(!is.null(rowAnnot1)){
            pvBar <- anno_barplot(rowAnnot1[[1]], bar_width=1, width=anno_width,
                                  which="row",
                                  axis_param=list(gp=gpar(fontsize=38)))
            ht_list <-  ht_list + rowAnnotation("Significance"=pvBar,
                                                show_annotation_name=FALSE)
        }
        if(!is.null(rowAnnot2)){
            fcBar <-  anno_barplot(rowAnnot2[[1]], bar_width=1, width=anno_width,
                                   which="row",
                                   axis_param=list(gp=gpar(fontsize=38)),
                                   gp=gpar(fill=ifelse(rowAnnot2[[1]]>0,
                                                       "red",
                                                       "blue")))
            ht_list <- ht_list + rowAnnotation("logFC"=fcBar,
                                               show_annotation_name=FALSE)

        }

         draw(ht_list, padding=unit(c(20, 10, 50, 10), "mm"),
             heatmap_legend_side = "left",
             annotation_legend_side="left")
        if(!is.null(rowAnnot1)){
            decorate_annotation("Significance",
            {grid.text(names(rowAnnot1),
                       y=unit(1.13, "npc")+ unit(2, "mm"),
                                                           rot=90, just="top",
                                                           gp=gpar(fontsize=38,
                                                                   fontface="bold"))})
        }
        if(!is.null(rowAnnot2)){
            decorate_annotation("logFC", {grid.text(names(rowAnnot2),
                                                    y=unit(1.15, "npc")+ unit(2, "mm"),
                                                    rot=90, just="top",
                                                    gp=gpar(fontsize=38,
                                                            fontface="bold"))})
        }


        ##anno_title <- c("Significance",
                            ##"log10(p-Value)"=expression(log['10']("p-value")),
                        ##"logFC"=expression(log['2']("Fold Change")))
        ##print(anno_title)
        ##browser()



        ##^ I changed the titles in a way that requires it from the
        ##user. If you decide to return it to normal use grid.text(anno_title[2])
        dev.off.if(doDevOff=TRUE)

    }
}
