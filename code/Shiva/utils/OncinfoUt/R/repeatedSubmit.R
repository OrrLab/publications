#' To submit jobs like training deep models with checkpoints multiple times sequentially.
#'
#' @param mpiFilePath The full path to the mpi file.
#' @param numRepeats The number of times you wish to run the job sequentially.
#'
#' @export
#'
repeatedSubmit <- function(mpiFilePath, numRepeats) {
    jobName <- sub("\\.slurm$", "", basename(mpiFilePath))
    lines0 <- NULL
    for (rep in seq_len(numRepeats))
        lines0 <- c(lines0, paste("JOB", paste0(jobName, "_", rep), mpiFilePath))
    for (rep in seq_len(numRepeats-1))
        lines0 <- c(lines0, paste("PARENT", paste0(jobName, "_", rep), "CHILD", paste0(jobName, "_", rep+1)))
    tmp0 <- tempfile()
    writeLines(lines0, con=tmp0)
    system2(command="python3",
            args = c(system.file("script/sdag.py", package=utils::packageName()), tmp0))
    unlink(tmp0)
}
