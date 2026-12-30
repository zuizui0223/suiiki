# Read original RDS in R; preserve only candidate rows, not full DB in artifact.
o <- "biotime_source"
p <- file.path(o,"biotime_v2_query_15April25.rds")
m <- file.path(o,"candidate_studies.csv")
if (!file.exists(p) || !file.exists(m)) {cat("BIOTIME_RAW SKIPPED missing verified source\n"); quit(status=0)}
a <- readRDS(p)
stopifnot(is.data.frame(a))
cat("BIOTIME_SCHEMA",nrow(a),paste(names(a),collapse="|"),"\n")
names(a) <- toupper(names(a))
stopifnot("STUDY_ID" %in% names(a))
ids <- read.csv(m,check.names=FALSE)$STUDY_ID
b <- a[as.character(a$STUDY_ID) %in% as.character(ids),,drop=FALSE]
write.csv(b,file.path(o,"candidate_observations.csv"),row.names=FALSE)
cat("BIOTIME_RAW",nrow(b),length(unique(b$STUDY_ID)),"\n")
