png.if <- function(doPng, pngFile, ...){
    ##Shiva wrote this script on 03-03-20233 to add felexibility to
    ##save plots as png
    if(doPng){
        log_info("Saving png file...")
        png(file=pngFile, ...)
    }
}
