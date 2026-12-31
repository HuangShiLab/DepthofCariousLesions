# 中文稿图 11 · JDR Fig. S7 · 原始数据复算版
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

output <- file.path(outd, "fig11_genefam_scan.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("B")
# These are the full scan's asymptotic p and BH q values, not the 14-candidate test.
U <- colSums(a$rg[seq_len(a$nx),,drop=FALSE])-a$nx*(a$nx+1)/2
tests <- data.frame(feature=colnames(a$dCg),p=a$pv_scan,q=a$q_scan,
                    delta=2*U/(a$nx*a$ny)-1)
candidate_panels(a$dCg,a$grp,tests,"Top UniRef90 spatial-change candidates",3722)
