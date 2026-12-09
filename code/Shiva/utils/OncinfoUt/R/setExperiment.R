## Shiva 2023-09-06
#' Sets experiment
#' This Function will look into your yaml experiments folder and sets
#' the experiment based on user's choice.
#'
#' @param allExperiments Use this argument in the case you have a
#'     vector of experiment assigned before calling this function
#' @param exPath Path to the "experiments" config folder. The deafult
#'     is ./experiments
#' @param sep In case of multiple input, how to separate them. The
#'     deafult is ","
#' @returns experiment
#'
#' @examples
#' if(!"experiment" %in% ls()){
#'    experiment <- setExperiment()
#' } else{
#'    experiment <- setExperiment(experiment=experiment)}
#' exCon <- loadExperimentConfig(experiment=experiment)
#'
#' @export
#'
setExperiment <- function(experiment=NULL, allExperiments=NULL,
                          sep=",", exPath="./experiments"){

    ## experiments=?
    if(!is.null(allExperiments)){
        experiments <- allExperiments        
    } else { ## Reading from exPath:
        if(!file.exists(exPath)){
            stop(exPath, " doesn't exists! If you want to use experiment yaml files",
                 " to set your experiment, make sure ", exPath, " exists.")
        }
        yamls <- basename(list.files(path=exPath, pattern="*.yaml"))
        if(length(yamls)==0){
            stop("No experiments has been created in ", exPath,
                 " ! Please create a yaml file first.")
        } else {
            experiments <- gsub("\\.yaml$","", yamls)
        }
    }
    
    ## Choosing:
    experiment <- chooseFrom(what="experiment", allOptions=experiments,
                             optionIn=experiment, sep=sep)
    return(experiment)
}
