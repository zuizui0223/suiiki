# Extract published movement-fit data from pinned package without refitting.
dir.create("movement_calibration", showWarnings=FALSE)
e <- new.env()
load("fishmove_source/R/sysdata.rda", envir=e)
stopifnot(exists("datafishmove", envir=e))
d <- get("datafishmove", envir=e)
stopifnot(all(c("FAMILY","SPECIES","TIME","SIGMA_STAT","SIGMA_MOB","p","REP") %in% names(d)))
write.csv(d,"movement_calibration/fishmove_study_rows.csv",row.names=FALSE)
cat("FISHMOVE_RAW", nrow(d), length(unique(d$SPECIES)), "\n")
