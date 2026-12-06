# Explicit ID join and bounded column-block read; no full matrix in memory.
args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]
p <- args[2]
work <- args[3]
out <- args[4]
library(fst)
library(jsonlite)
m <- metadata_fst(p)
n <- m$nrOfRows
cols <- m$columnNames
stopifnot(n==1533471, identical(cols,paste0("V",1:469)))
ids <- read_fst(p,columns="V1")$V1
stopifnot(is.numeric(ids),all(is.finite(ids)),all(ids==trunc(ids)),all(ids>0),all(ids<=2147483647))
if (mode=="ids") {
  con <- file(file.path(work,"fst_ids.i32"),"wb")
  writeBin(as.integer(ids),con,size=4,endian="little")
  close(con)
  cat("DRYVER_FST_IDS ",toJSON(list(rows=n,unique_ids=length(unique(ids)),min=min(ids),max=max(ids)),auto_unbox=TRUE),"\n",sep="")
} else if (mode=="states") {
  fp <- file.path(work,"needed_ids.i32")
  needed <- readBin(fp,"integer",n=file.info(fp)$size/4,size=4,endian="little")
  stopifnot(length(needed)>0,length(needed)<=750000,!anyDuplicated(needed))
  # This decoder may select the first row only AFTER the full history
  # audit proves all duplicate states identical for every selected ID.
  ar <- fromJSON(file.path(out,"fst_id_audit.json"))
  stopifnot(isTRUE(ar$published_class_totals_match))
  valid <- readBin(file.path(work,"fst_ids.i32"),"integer",n=ar$usable_unique_ids,size=4,endian="little")
  stopifnot(length(valid)==ar$usable_unique_ids,all(needed %in% valid))
  index <- match(needed,ids)
  stopifnot(!anyNA(index))
  con <- file(file.path(work,"monthly_subset.u8"),"wb")
  # Published WRR Table 3 counts; exact full matrix reconciliation.
  expected <- c(690269534,413786,549107,1742476,24689525)
  counts <- numeric(5)
  for (start in seq(2,469,by=12)) {
    last <- min(start+11,469)
    block <- read_fst(p,columns=cols[start:last])
    for (j in seq_len(ncol(block))) {
      v <- block[[j]]
      if (!is.numeric(v)||anyNA(v)||any(!is.finite(v))||any(v!=trunc(v))||any(v<0|v>4)) stop("Unresolved exported class codes")
      v <- as.integer(v)
      counts <- counts+tabulate(v+1L,nbins=5L)
      writeBin(as.raw(v[index]),con)
    }
    rm(block);gc(verbose=FALSE)
  }
  close(con)
  stopifnot(sum(counts)==n*468)
  result <- list(rows=n,months=468,requested_reaches=length(needed),class_counts=as.list(setNames(counts,0:4)),
      published_class_totals_match=all(counts==expected),
      subset_bytes=file.info(file.path(work,"monthly_subset.u8"))$size,
      scope="native ID selected subset in chronological month-major order; raw subset not published as artifact")
  write_json(result,file.path(out,"monthly_state_receipt.json"),auto_unbox=TRUE,pretty=TRUE)
  cat("DRYVER_MONTHLY_STATES ",toJSON(result,auto_unbox=TRUE),"\n",sep="")
  if(!result$published_class_totals_match) stop("Published Table 3 totals differ; stop interpretation")
} else stop("Unknown mode")
