# Inspect BioTIME v2 raw data and extract freshwater fish sampling records.
# Do not redistribute full source; derived data only in CI artifacts, subject to source terms.
args <- commandArgs(trailingOnly=TRUE)
d <- args[1]; out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
meta <- read.csv(file.path(d,"metadata.csv"),check.names=FALSE,stringsAsFactors=FALSE)
norm <- function(s) gsub("[^a-z0-9]","",tolower(s))
pick <- function(x, keys, required=TRUE) {
  nm <- names(x); idx <- match(keys,norm(nm),nomatch=0); idx <- idx[idx>0]
  if(!length(idx)) {if(required) stop(paste("Missing",paste(keys,collapse="/"),"from",paste(nm,collapse=","))); return(NULL)}
  nm[idx[1]]
}
cat("BIO_META_SCHEMA",paste(names(meta),collapse="|"),"\n")
id <- pick(meta,c("studyid","study"))
realm <- pick(meta,c("realm","system","environment"))
taxa <- pick(meta,c("taxa","taxon","taxonomicgroup","taxagroup"))
cat("BIO_REALM_VALUES",paste(unique(meta[[realm]]),collapse="|"),"\n")
cat("BIO_TAXA_VALUES",paste(unique(meta[[taxa]]),collapse="|"),"\n")
fish <- grepl("freshwater",meta[[realm]],ignore.case=TRUE) & grepl("fish",meta[[taxa]],ignore.case=TRUE)
fish[is.na(fish)] <- FALSE
m <- meta[fish, , drop=FALSE]
if(!nrow(m)) stop("No freshwater fish study IDs")
write.csv(m,file.path(out,"fish_study_metadata.csv"),row.names=FALSE)
x <- readRDS(file.path(d,"raw.rds"))
cat("BIO_RAW_SCHEMA",paste(names(x),collapse="|"),"\n")
if(!is.data.frame(x))stop("Expected BioTIME query table")
sid <- pick(x,c("studyid","study")); yr <- pick(x,c("year","sampleyear"))
ii <- which(as.character(x[[sid]]) %in% as.character(m[[id]]) & x[[yr]]>=2017 & x[[yr]]<=2023)
cat("BIO_FISH_OVERLAP_ROWS",length(ii),"\n")
if(!length(ii))stop("No fish records in JRC-covered years")
y <- x[ii,,drop=FALSE];rm(x);gc()
# Explicit field mapping with fail-closed behavior. Never silently infer dates or abundance.
get <- function(keys,required=TRUE) {k <- pick(y,keys,required);if(is.null(k))rep(NA,nrow(y))else y[[k]]}
sp <- get(c("validname","genusspecies","scientificname","taxonname","speciesname"),FALSE)
cat("BIO_TAXON_RESOLUTION",paste(names(table(get(c("resolution"),FALSE))),as.integer(table(get(c("resolution"),FALSE))),sep=":",collapse="|"),"\n")
cat("BIO_VALIDNAME_NONMISSING",sum(!is.na(sp)&nzchar(trimws(sp))),"\n")
gen <- get(c("genus"),FALSE);spe <- get(c("species"),FALSE)
if(all(is.na(sp))) {
  sp <- ifelse(!is.na(gen)&!is.na(spe),paste(gen,spe),NA)
  # Some datasets already store the binomial in SPECIES.
  full <- !is.na(spe)&grepl("^[A-Z][a-z]+ [a-z]",spe)
  sp[full] <- spe[full]
}
z <- data.frame(study=get(c("studyid","study")),year=get(c("year","sampleyear")),
  month=get(c("month","samplemonth"),FALSE),day=get(c("day","sampleday"),FALSE),
  lat=get(c("latitude","lat")),lon=get(c("longitude","long","lon")),
  species=sp,abundance=get(c("abundance","abund","individuals","count"),FALSE),
  biomass=get(c("biomass"),FALSE),
  sample=get(c("sampleid","sampledesc","samplename","sample"),FALSE),
  resolution=get(c("resolution"),FALSE),
  stringsAsFactors=FALSE)
write.csv(z,gzfile(file.path(out,"fish_records.csv.gz")),row.names=FALSE)
cat("BIO_FISH_EXTRACT",nrow(z),length(unique(z$study)),"\n")
