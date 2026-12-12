# snmf_project.R: load an LEA sNMF project from where its file lies now.
#
# LEA's .snmfProject stores projDir as an absolute path when snmf() runs, and
# load.snmfProject() rebuilds every run's path from it. A project made before the
# clinego launcher holds /pipeline/<P>_results/... (the launcher mounts projects at
# /data and bakes the code at /pipeline), and a tree copied under another project
# name holds the source tree's path. Either way load.snmfProject() fails, or reads
# another project's runs. load_snmf_project() loads a temporary copy of the project
# file whose projDir is the file's own directory; the project file is never changed.
load_snmf_project <- function(path) {
    here <- paste0(dirname(normalizePath(path, mustWork = TRUE)), "/")
    txt  <- readLines(path, warn = FALSE)
    hit  <- grepl('projDir = "', txt, fixed = TRUE)
    if (sum(hit) != 1L)
        stop("load_snmf_project: expected one projDir line in ", path, ", found ", sum(hit))
    txt  <- sub('projDir = "[^"]*"', paste0('projDir = "', here, '"'), txt)
    tmp  <- tempfile(fileext = ".snmfProject")
    writeLines(txt, tmp)
    LEA::load.snmfProject(tmp)
}
