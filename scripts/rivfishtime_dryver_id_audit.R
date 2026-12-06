# Audit duplicate native IDs before resolving any monthly state.
# Identical duplicate histories may share a state record; discordant
# duplicates remain unknown for all months, never select arbitrary row.
args <- commandArgs(trailingOnly=TRUE)
p <- args[1]
work <- args[2]
out <- args[3]
library(fst)
library(jsonlite)
m <- metadata_fst(p)
n <- m$nrOfRows
cols <- m$columnNames
stopifnot(n==1533471, identical(cols,paste0("V",1:469)))
ids <- read_fst(p,columns="V1")$V1
stopifnot(is.numeric(ids),all(is.finite(ids)),all(ids==trunc(ids)),all(ids>0),all(ids<=2147483647))
ids <- as.integer(ids)
dup <- duplicated(ids)|duplicated(ids,fromLast=TRUE)
unique_dup <- sort(unique(ids[dup]))
dup_rows <- which(dup)
first <- match(ids[dup_rows],ids)
conflict <- rep(FALSE,length(dup_rows))
bad_count <- numeric(length(dup_rows))
counts <- numeric(5)
expected <- c(690269534,413786,549107,1742476,24689525)
for (start in seq(2,469,by=12)) {
  block <- read_fst(p,columns=cols[start:min(start+11,469)])
  for (j in seq_len(ncol(block))) {
    v <- block[[j]]
    if (!is.numeric(v)||anyNA(v)||any(!is.finite(v))||any(v!=trunc(v))||any(v<0|v>4)) stop("Unresolved exported class codes")
    v <- as.integer(v)
    counts <- counts+tabulate(v+1L,nbins=5L)
    if(length(dup_rows)) {
      different <- v[dup_rows]!=v[first]
      conflict <- conflict|different
      bad_count <- bad_count+as.numeric(different)
    }
  }
  rm(block);gc(verbose=FALSE)
}
stopifnot(sum(counts)==n*468)
bad <- sort(unique(ids[dup_rows[conflict]]))
agree <- setdiff(unique_dup,bad)
valid <- sort(setdiff(unique(ids),bad))
write_i32 <- function(v,name){
  con <- file(file.path(work,name),"wb");writeBin(as.integer(v),con,size=4,endian="little");close(con)
}
write_i32(ids,"fst_all_ids.i32")
write_i32(valid,"fst_ids.i32")
write_i32(bad,"fst_conflicting_ids.i32")
tab <- table(ids[dup_rows])
summary <- list(rows=n,unique_ids=length(unique(ids)),
    duplicate_ids=length(unique_dup),rows_in_duplicate_groups=length(dup_rows),
    duplicate_excess_rows=n-length(unique(ids)),
    multiplicity_histogram=as.list(table(as.integer(tab))),
    identical_history_duplicate_ids=length(agree),
    discordant_history_duplicate_ids=length(bad),
    max_disagreeing_months_in_duplicate_row=if(length(bad_count))max(bad_count) else 0,
    duplicate_id_examples=head(unique_dup,20),discordant_id_examples=head(bad,20),
    usable_unique_ids=length(valid),min_id=min(ids),max_id=max(ids),
    raw_class_counts=as.list(setNames(counts,0:4)),
    published_class_totals_match=all(counts==expected),
    scope="all 468 monthly columns compared within each duplicate ID; conflicting IDs excluded, identical histories collapsed only for state lookup")
write_json(summary,file.path(out,"fst_id_audit.json"),auto_unbox=TRUE,pretty=TRUE)
cat("DRYVER_DUPLICATE_ID_AUDIT ",toJSON(summary,auto_unbox=TRUE),"\n",sep="")
if(!summary$published_class_totals_match) stop("Published raw class totals differ; stop interpretation")
