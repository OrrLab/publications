## Shiva wrote this script for the task downloadGeo.
## 2026-12-21
##
## Makes sure the input Excel file is in the data folder, before prepRaw reads
## it. If it is missing, it is downloaded from GEO (series GSE361338), into a
## folder that is created if needed. Either way the file must match its md5.
## Nothing is downloaded if the file is already there.
##
## Which file: chosen by selectInputFile() in settings.R. Links and md5:
## rawFiles in application.yaml. If the download fails (e.g. the GEO record is
## still private), the pipeline stops here and says where to put the file.
##
## Expects in the environment (set by runall.R): exCon, task, taskParams.
## Output: <data folder>/<taskParams$rawFile>

## Timing:
starTime <- Sys.time()

if(is.null(taskParams$rawFile))
    stop("[", task, "] No input file is set (rawFile or geoFile in params: ",
         "common of the experiment yaml).")
getInputData(dataDir=exCon$datasetPath, fileName=taskParams$rawFile,
             sources=exCon$dataset$rawFiles)

log_info("[{task}] done in {format(round(Sys.time() - starTime, 1))}.")
