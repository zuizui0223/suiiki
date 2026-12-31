# Export presence from the public companion technical article's versioned RDS tables.
# Use only source identifiers with exact and unique metadata mapping.
options(stringsAsFactors=FALSE)
out <- "edna_tech"
dir.create(out, showWarnings=FALSE)
root <- "tech_raw"
old <- readRDS(file.path(root, "1_Original_SpeTableStan.RDS"))
new <- readRDS(file.path(root, "2_Format_SeperateDataset_Spetb_LocalAssign_Basin.RDS"))
meta_new <- read.csv(file.path(root,"2_Format_SeperateDataset_SR.csv"), check.names=FALSE)
meta_old <- read.csv(file.path(root,"1_Original_SR.csv"), check.names=FALSE)
all_pa <- list(); all_audit <- list()
for (mode in c("Re","Ori")) {
  a <- if (mode=="Re") new else old
  m <- if (mode=="Re") meta_new else meta_old
  stopifnot(is.list(a), !is.null(names(a)), !anyDuplicated(names(a)))
  for (tid in names(a)) {
    v <- as.matrix(a[[tid]])
    stopifnot(!is.null(rownames(v)), !is.null(colnames(v)), !anyDuplicated(colnames(v)))
    suppressWarnings(storage.mode(v) <- "double")
    # DataID and ID are explicit source study/matrix identifiers.
    g <- if (mode=="Re") m[which(m$ID==tid),,drop=FALSE] else m[which(m$DataID==tid),,drop=FALSE]
    if (nrow(g)==0) {
      cat("MATRIX_NO_METADATA",mode,tid,dim(v),head(colnames(v),3),"\n")
      next
    }
    keys <- list(samID=as.character(g$samID),
                 river_site=paste(g$N_RivID,g$N_SiteID,sep="_"),
                 item_site=paste(g$ItemID,g$N_SiteID,sep="_"),
                 site=as.character(g$N_SiteID))
    counts <- c()
    for (k in colnames(v)) {
      candidates <- unique(unlist(lapply(keys,function(z) as.character(g$samID[which(z==k)]))))
      candidates <- candidates[!is.na(candidates)&nzchar(candidates)]
      taxa <- unique(rownames(v)[which(is.finite(v[,k]) & v[,k]>0)])
      mapped <- length(candidates)==1
      sam <- if(mapped) candidates[1] else NA_character_
      ref <- if (mapped) unique(if(mode=="Re") g$nSpes_B[g$samID==sam] else g$SR[g$samID==sam]) else NA_real_
      ref <- ref[is.finite(ref)]
      # The technical paper's nSpes_B is intended to be the standardized basin-assignment count.
      # Require exact row/column count agreement for primary unified data.
      verified <- if(mode=="Re") mapped && length(ref)==1 && ref[1]==length(taxa) else mapped
      all_audit[[length(all_audit)+1]] <- data.frame(mode=mode,table_id=tid,column=k,samID=sam,
           mapped=mapped,verified=verified,richness=length(taxa),
           tech_richness=if(length(ref)==1) ref[1] else NA_real_)
      if(verified && length(taxa)) all_pa[[length(all_pa)+1]] <- data.frame(mode=mode,table_id=tid,samID=sam,taxon=taxa)
    }
    cat("MATRIX_TABLE",mode,tid,"rows",nrow(v),"cols",ncol(v),"col_sample",paste(head(colnames(v),3),collapse="|"),"taxon_sample",paste(head(rownames(v),3),collapse="|"),"\n")
  }
}
stopifnot(length(all_audit)>0)
audit <- do.call(rbind,all_audit)
write.csv(audit,file.path(out,"matrix_audit.csv"),row.names=FALSE)
if(length(all_pa)) write.csv(unique(do.call(rbind,all_pa)),file.path(out,"presence.csv"),row.names=FALSE)
cat("MATRIX_SUMMARY\n")
print(with(audit,table(mode,mapped,verified)))
if(length(all_pa)) print(with(unique(do.call(rbind,all_pa)[,c("mode","samID")]),table(mode)))
stopifnot(any(audit$verified))
