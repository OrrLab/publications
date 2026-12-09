## Shiva, 2026-12-09.
#' Make sure an input file is in the data folder, and that it is the expected
#' file.
#'
#' If the file is missing and a download link is known, it is downloaded
#' (unzipped if the link ends in .gz, as GEO may serve it). If an md5 is known,
#' the file must match it.
#'
#' @param dataDir character. The data folder.
#' @param fileName character. The file name, e.g. "Initial_Dataset_Updated_7-9-26.xlsx".
#' @param sources list. Named by file name; each element may have `url`
#'   (download link) and `md5`. A file not listed only has to exist.
#' @return The file path, invisibly.
getInputData <- function(dataDir, fileName, sources=NULL) {
    dest <- file.path(dataDir, fileName)
    url <- sources[[fileName]][["url"]]
    md5 <- sources[[fileName]][["md5"]]
    if (!file.exists(dest)) {
        if (is.null(url))
            stop("Input file not found: ", dest, "\nNo download link is set ",
                 "for it (rawFiles in application.yaml). Put ", fileName,
                 " in ", dataDir, " and run again.")
        log_info("Downloading ", url)
        dir.create(dataDir, recursive=TRUE, showWarnings=FALSE)
        oldTimeout <- options(timeout=max(1800, getOption("timeout")))
        on.exit(options(oldTimeout), add=TRUE)
        tmp <- tempfile(tmpdir=dataDir)
        on.exit(unlink(tmp), add=TRUE)
        utils::download.file(url, destfile=tmp, mode="wb")
        if (grepl("\\.gz$", url)) {
            inCon <- gzfile(tmp, "rb")
            outCon <- file(dest, "wb")
            repeat {
                chunk <- readBin(inCon, "raw", n=1e7)
                if (length(chunk) == 0) break
                writeBin(chunk, outCon)
            }
            close(inCon)
            close(outCon)
        } else {
            file.copy(tmp, dest)
        }
    }
    if (!is.null(md5)) {
        md5Found <- unname(tools::md5sum(dest))
        if (md5Found != md5)
            stop(dest, " is not the expected file (md5 ", md5Found,
                 ", expected ", md5, ").")
        log_info("Input file checked (md5 ", md5, "): ", dest)
    }
    invisible(dest)
}
