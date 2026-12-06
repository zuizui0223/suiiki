# Inspect only the actual FST metadata and tiny samples, not the 718m cell matrix.
args <- commandArgs(trailingOnly=TRUE)
p <- args[1]
out <- args[2]
library(fst)
library(jsonlite)
m <- metadata_fst(p)
n <- m$nrOfRows
cols <- m$columnNames
if (length(n) != 1 || length(cols) < 2) stop("Unexpected FST metadata")
# Source model code places native reach ID in column 1, then Jan 1981
# through Dec 2019. Verify shape and name order; do not recode classes.
first <- read_fst(p, columns=cols[c(1,2,length(cols))], from=1,to=3)
last <- read_fst(p, columns=cols[c(1,2,length(cols))], from=max(1,n-2),to=n)
result <- list(rows=n, columns=length(cols), column_names=cols,
               first_rows=first,last_rows=last,
               expected_shape=(n == 1533471 && length(cols) == 469),
               scope="FST metadata and small samples only, not a validated geometry or temporal network join")
write_json(result,out,auto_unbox=TRUE,pretty=TRUE,na="null")
cat("DRYVER_FST_METADATA ",toJSON(result,auto_unbox=TRUE,na="null"),"\n",sep="")
