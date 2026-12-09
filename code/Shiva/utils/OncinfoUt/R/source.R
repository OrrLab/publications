#' Sources an R script if it is added to the repository.
#'
#' If git is available and the current repository is among the lab repositories,
#' first checks whether the script is added to the repository in which it resides.
#' If not, we stop with an error. Otherwise, the R [base::source()] function is called.
#'
#' @param file A connection or a character string passed to source()
#' @param doCheck If TRUE (default), the check is done.
#' @param local Determines which environment to use similar to the same argument
#' in [base::source()].
#' @param ... Other parameters passed to source().
#' @return The output of source().
#'
#' @seealso 
#'   [base::source()], 
#'   [base::sys.source()] 
#'
#' @export
#'
source <- function(file, doCheck=TRUE, verbose=getOption("verbose"), local=FALSE, ...){

    ## Checking:
    if (doCheck){
        origPath <- getwd()
        destPath <- dirname(file)
        setwd(destPath)
        ## Do we have git?
        gitV <- suppressWarnings(system("git --version", intern=TRUE))
        isGit  <- grepl(gitV, pattern="version")
        ## Was it cloned from habilzare?
        remotes <- suppressWarnings(system("git remote -v", intern=TRUE))
        isHz <- any(grepl(remotes, pattern="habilzare"))
        ## Running in the lab?
        inOncinfo <- isGit & isHz
        if (inOncinfo){
            ## Does file exist?
            if(!file.exists(basename(file))) {
                setwd(origPath)
                stop("The file: ", file, " does not exist!")
            }
            if(verbose)
                print("Checking whether the script is added to the repository...")
            ## Added?
            command1 <- paste("git clean -n", basename(file))
            gitCleanLines <- suppressWarnings(system(command1, intern=TRUE))
            errorNotAddedToGit <- paste("Oncinfo::source(), You did not add", file, "to its repository!")
            if (length(gitCleanLines) > 0) {
                setwd(origPath)
                stop(errorNotAddedToGit)
            }
        }
        setwd(origPath)
    }
    ## The environment:
    if (isTRUE(local))
        local <- parent.frame()
    ##^ We need the grandparent, which is the environment from which this function is called.
    ## Sourcing:
    sourced <- base::source(file, verbose=verbose, local=local, ...)
    invisible(sourced)
}
