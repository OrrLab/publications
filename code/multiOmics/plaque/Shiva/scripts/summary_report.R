## Shiva wrote this script for the task summaryReport.
## 2026-12-09
##
## Renders taskParams$rmd (reports/summary_report.Rmd) into one self-contained
## HTML file: the pipeline, the MAE, QC numbers and selected paper figures. The
## report only reads the outputs of the earlier tasks of the experiment, so
## this task runs last and takes seconds.
##
## Expects in the environment (set by runall.R): exCon, task, taskParams,
## experimentPath, dataPath.
## Output: <experimentPath>/summaryReport/summary_report.html
## Needs pandoc. RStudio comes with it; elsewhere install it from
## https://pandoc.org. Without pandoc the task is skipped with a warning, so
## the rest of the pipeline is not affected.

## Timing:
starTime <- Sys.time()

log_info("[{task}] Summary report of experiment {exCon$experiment}...")
taskPath <- file.path(exCon$experimentPath, task)
dir.create(taskPath, recursive=TRUE, showWarnings=FALSE)

if(!rmarkdown::pandoc_available("2.0")) {
    log_warn("[{task}] pandoc was not found, so the report was not made. ",
             "Install pandoc (https://pandoc.org), or run from RStudio, ",
             "then run the task summaryReport again.")
} else {
    ## The report runs in its own environment, which still sees the
    ## pipeline's variables (exCon, taskParams, ...). Paths in the report are
    ## relative to this folder; knitr's temporary files go to tempdir().
    reportFile <- rmarkdown::render(
        input=taskParams$rmd,
        output_file="summary_report.html",
        output_dir=taskPath,
        intermediates_dir=tempdir(),
        knit_root_dir=getwd(),
        envir=new.env(parent=globalenv()),
        quiet=TRUE)
    log_info("[{task}] Report: {reportFile}")
}

log_info("[{task}] done in {format(round(Sys.time() - starTime, 1))}.")
