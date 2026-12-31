# Run all manuscript figures, or only the Chinese figure numbers passed to Rscript.
# Examples: Rscript --vanilla Scripts/make_report_figs.R
#           Rscript --vanilla Scripts/make_report_figs.R 1 3 7
main <- function() {
  files <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, "")
  files <- files[nzchar(files)]
  cli <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  here <- if(length(files)) dirname(normalizePath(tail(files,1))) else if(length(cli))
    dirname(normalizePath(sub("^--file=","",cli[1]))) else file.path(getwd(),"Scripts")
  inputs <- list.files(file.path(here,"Figures"),"^fig[0-9]+_.*[.]R$",full.names=TRUE)
  ids <- as.integer(sub("^fig([0-9]+)_.*","\\1",basename(inputs)))
  if (!identical(sort(ids),1:12)) stop("Expected one R script for each of figures 1 to 12.")
  args <- if(length(files)) character() else commandArgs(trailingOnly=TRUE)
  if (any(!args %in% as.character(1:12))) stop("Choose figure numbers between 1 and 12.")
  selected <- if(length(args)) unique(as.integer(args)) else 1:12
  for (n in selected) {
    script <- inputs[match(n,ids)]
    message("Figure ",n,": ",basename(script))
    status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
    if(status!=0) stop("Figure ",n," failed with exit code ",status)
    image <- file.path(dirname(here),"Results","rerun","Figures",sub("[.]R$",".png",basename(script)))
    if(!file.exists(image) || file.size(image)==0) stop("Missing output: ",image)
  }
  message("Completed ",length(selected)," figure(s).")
}
main()
