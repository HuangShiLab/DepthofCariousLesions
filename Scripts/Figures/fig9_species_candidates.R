# 中文稿图 9 · JDR Fig. S5 · 原始数据复算版
# 直接运行本文件即可。可从项目根目录 source()，也可从任意目录用 Rscript 运行。
script_path <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(normalizePath(frame$ofile))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(normalizePath(sub("^--file=", "", arg[1])))
  NULL
}
script <- script_path()
root <- if (is.null(script)) getwd() else dirname(dirname(dirname(script)))
data_dir <- file.path(root, "Data")
outd <- file.path(root, "Results", "rerun", "Figures")
dir.create(outd, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(data_dir), dir.exists(outd))

output <- file.path(outd, "fig9_species_candidates.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("A")
D <- a$dCLR
colnames(D) <- sub("^s__","",colnames(D))
tests <- data.frame(feature=colnames(D),p=a$pv,q=a$qBH,delta=a$dl)
candidate_panels(D,a$grp,tests,"Top species-level spatial-change candidates",4162)
