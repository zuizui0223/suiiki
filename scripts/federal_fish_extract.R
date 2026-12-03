# Generate the published finsyncR v1.0.0 species CPUE matrix.
# Do not silently substitute current GitHub, a new source version, or another agency.
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
stopifnot(as.character(packageVersion("finsyncR")) == "1.0.0")
suppressPackageStartupMessages(library(finsyncR))
cat("FIN_SYNC_VERSION",as.character(packageVersion("finsyncR")),"\n")
cat("FIN_SYNC_DEPENDENCIES",paste(sapply(c("dplyr","tidyr","stringr","httr","data.table","lubridate","bit64","magrittr","tidyselect"),function(x)paste(x,packageVersion(x))),collapse="|"),"\n")
# Same agency, taxonomic level and method documented in the original protocol.
x <- getFishData(dataType="abun",taxonLevel="Species",agency=c("USGS","EPA"),
                 standardize="CPUE",hybrids=FALSE,sharedTaxa=FALSE,boatableStreams=FALSE)
if(!is.data.frame(x) || nrow(x)==0) stop("No fish matrix generated")
required <- c("Agency","SampleID","ProjectLabel","SiteNumber","StudyReachName","CollectionDate","COMID",
              "SampleTypeCode","SampleMethod","MethodEffort","MethodEffort_units","FishCollection")
cat("FIN_SYNC_OUTPUT_COLUMNS",paste(head(names(x),75),collapse="|"),"\n")
cat("FIN_SYNC_AGENCIES",paste(names(table(x$Agency,useNA="ifany")),table(x$Agency,useNA="ifany"),sep=":",collapse="|"),"\n")
if(!all(required %in% names(x))) stop(paste("Missing columns",paste(setdiff(required,names(x)),collapse="|")))
if(!setequal(unique(as.character(x$Agency)),c("USGS","EPA"))) stop("Expected both federal agencies")
if(anyDuplicated(names(x))) stop("Duplicate output columns")
# The official R function returns a data frame and its taxon columns use R
# syntactic names. Preserve them and all covariates, not an invented crosswalk.
write.csv(x,file.path(out,"fish.csv"),row.names=FALSE,na="NA",fileEncoding="UTF-8")
cat("FIN_SYNC_OUTPUT",nrow(x),ncol(x),"\n")
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
