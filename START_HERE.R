# Provenance: Original archive R/START_HERE.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# Run this file with source(file.choose(), encoding="UTF-8") in RStudio.
# Select START_HERE.R. No analysis or plotting is triggered on loading.
script_dir <- local({
 z=unlist(lapply(sys.frames(),function(e)if(!is.null(e$ofile))as.character(e$ofile) else NULL))
 if(length(z))dirname(normalizePath(tail(z,1),winslash="/",mustWork=TRUE)) else getwd()
})
read_step=function(file)source(file.path(script_dir,file),local=.GlobalEnv,encoding="UTF-8",echo=FALSE)
read_step("00_start.R")
read_step("CD8_helpers.R")
resume_run=function(folder){
 folder=normalizePath(folder,winslash="/",mustWork=TRUE)
 stopifnot(file.exists(file.path(folder,"00_packages.csv")))
 out<<-folder;message(out)
}
step=function(id){
 files=c("L1"="L1.R","L4"="L4.R","L5"="L5.R","L6"="L6.R","01"="01_prepare.R","02"="02_atlas.R","03"="03_CellChat.R",setNames(paste0("F",1:7,".R"),paste0("F",1:7)))
 stopifnot(length(id)==1,id%in%names(files))
 log=file.path(out,"run_log.txt")
 cat(format(Sys.time()),id,"START\n",file=log,append=TRUE)
 set.seed(4753288)
 tryCatch({read_step(files[[id]]);gc();cat(format(Sys.time()),id,"DONE\n",file=log,append=TRUE);message(id," complete: ",out)},
 error=function(e){cat(format(Sys.time()),id,"ERROR",conditionMessage(e),"\n",file=log,append=TRUE);stop(conditionMessage(e),call.=FALSE)})
 invisible(out)
}
message('Ready. Run step("01") first. Copy the output path for resuming.')

# 24 GB route, run manually one step at a time.
# step("01")
# step("L4")  # CD8 DE tables, no atlas or tau
# step("L5")  # F5C
# step("L1")  # F1D-F
# step("F7")
# step("F2")
# step("L6")  # F6D-E, checks raw mapping
# Avoid 02 and 03 until sufficient memory is available.
