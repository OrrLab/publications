## Shiva, 2026-12-09. 2026-12-21: several links per file; a download is checked
## before it gets its final name.
#' Make sure an input file is in the data folder, and that it is the expected
#' file.
#'
#' If the file is missing and download links are known, they are tried in
#' order until one gives the expected file (unzipped if it is gzipped). The
#' download goes to a temporary file in the data folder and is renamed only
#' if it is complete and matches the md5, so a failed download never leaves a
#' bad file behind. A file that is already there is never replaced; if an md5
#' is known, it must match.
#'
#' @param dataDir character. The data folder; created if needed.
#' @param fileName character. The file name, e.g.
#'   "GSE361338_Initial_Dataset_plaque.xlsx".
#' @param sources list. Named by file name; each element may have `url`
#'   (one or more download links), `md5` and `accession` (GEO accession, for
#'   the error message). A file not listed only has to exist.
#' @return The file path, invisibly.
getInputData <- function(dataDir, fileName, sources=NULL) {
    dest <- file.path(dataDir, fileName)
    urls <- unlist(sources[[fileName]][["url"]])
    md5 <- sources[[fileName]][["md5"]]
    accession <- sources[[fileName]][["accession"]]

    if (file.exists(dest)) {
        if (!is.null(md5)) {
            md5Found <- unname(tools::md5sum(dest))
            if (md5Found != md5)
                stop(dest, " is not the expected file (md5 ", md5Found,
                     ", expected ", md5, ").",
                     if (length(urls) > 0) paste0("\nMove it away and run ",
                         "again to download the expected file."))
            log_info("Input file checked (md5 ", md5, "): ", dest)
        }
        return(invisible(dest))
    }

    if (length(urls) == 0)
        stop("Input file not found: ", dest, "\nNo download link is set ",
             "for it (rawFiles in application.yaml). Put ", fileName,
             " in ", dataDir, " and run again.")

    dir.create(dataDir, recursive=TRUE, showWarnings=FALSE)
    oldTimeout <- options(timeout=max(1800, getOption("timeout")))
    on.exit(options(oldTimeout), add=TRUE)
    tmp <- tempfile(pattern="download_", tmpdir=dataDir)
    on.exit(unlink(c(tmp, paste0(tmp, ".unzipped"))), add=TRUE)

    for (url in urls) {
        log_info("Downloading ", url)
        ## A warning counts as a failure too: download.file() only warns when
        ## the file is incomplete.
        problem <- tryCatch({
            status <- utils::download.file(url, destfile=tmp, mode="wb",
                                           quiet=TRUE)
            if (status != 0) stop("download.file() returned ", status)
            got <- .gunzipIfNeeded(tmp)
            md5Found <- unname(tools::md5sum(got))
            if (!is.null(md5) && md5Found != md5)
                stop("the server sent something else than the expected file ",
                     "(", format(file.size(got), scientific=FALSE), " bytes, md5 ", md5Found,
                     ", expected ", md5, ")")
            if (!file.rename(got, dest))
                stop("could not write ", dest)
            NULL
        }, warning=conditionMessage, error=conditionMessage)
        if (is.null(problem)) {
            checked <- if (is.null(md5)) "" else
                paste0(" and checked (md5 ", md5, ")")
            log_info("Input file downloaded", checked, ": ", dest)
            return(invisible(dest))
        }
        log_warn("Download failed: ", gsub("[{}]", "", problem))
    }
    ## Short, because R cuts error messages at 1000 characters; the reason each
    ## link failed is in the warnings above.
    stop("Could not download ", fileName, " (see the warnings above).",
         if (!is.null(accession)) paste0(
             "\nIf the GEO record ", accession, " is still private, download ",
             "the file in a web browser instead (reviewers: open the record ",
             "with the reviewer token)."),
         "\nOtherwise check your internet connection and run again. A file ",
         "downloaded by hand goes here:\n  ", dest)
}

## Unzips a gzipped file (recognized by its first two bytes, not its name) to
## <file>.unzipped. Returns the path of the file to use.
.gunzipIfNeeded <- function(file1) {
    if (!identical(readBin(file1, "raw", n=2), as.raw(c(0x1f, 0x8b))))
        return(file1)
    out <- paste0(file1, ".unzipped")
    inCon <- gzfile(file1, "rb")
    on.exit(close(inCon), add=TRUE)
    outCon <- file(out, "wb")
    on.exit(close(outCon), add=TRUE)
    repeat {
        chunk <- readBin(inCon, "raw", n=1e7)
        if (length(chunk) == 0) break
        writeBin(chunk, outCon)
    }
    out
}
