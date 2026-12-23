# Rscript 00_run_all.R [--redigitized]
# In RStudio open this file and click Source.
run_km <- function() {
 args <- commandArgs(trailingOnly=FALSE)
 from_source <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
 f <- if (!is.null(from_source)) from_source else sub("^--file=", "", grep("^--file=",args,value=TRUE)[1])
 wd <- getwd()
 prev <- options(km.redigitized="--redigitized" %in% args)
 on.exit({setwd(wd); options(prev)},add=TRUE)
 if (!is.na(f) && file.exists(f)) setwd(dirname(normalizePath(f)))
 stopifnot(file.exists("01_digitize_trials.R"))
 for (s in c("01_digitize_trials.R","02_reconstruct_trials.R","03_combine_3x2.R")) {
   message("Running ",s)
   source(s,local=new.env(parent=globalenv()),encoding="UTF-8")
   gc()
 }
 out <- if (getOption("km.redigitized")) "results/redigitized" else "results"
 writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
 message("Saved ",normalizePath(file.path(out,"Figure_3_combined_3x2.png")))
}
run_km()
