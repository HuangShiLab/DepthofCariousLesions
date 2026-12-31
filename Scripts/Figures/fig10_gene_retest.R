# 中文稿图 10 · JDR Fig. S6 · 原始数据复算版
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

output <- file.path(outd, "fig10_gene_retest.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("B")
# BH is applied to the evaluable subset of the 14 prespecified candidates.
tab <- as.data.frame(a$tab)
tab <- tab[order(tab$delta,decreasing=TRUE),]
tab$row <- rev(seq_len(nrow(tab)))
save_table(tab)
heading <- sprintf("Re-test of prior UniRef90 candidates (%d evaluable; %s filtered)",
                   nrow(tab),paste(a$cand[!a$pass],collapse=", "))
g <- ggplot(tab,aes(delta,row)) +
  geom_vline(xintercept=0,colour="grey75",linewidth=.35) +
  geom_point(aes(colour=p<.05),size=3.3) +
  scale_colour_manual(values=c("TRUE"="#D55E00","FALSE"="#777777"),guide="none") +
  geom_text(aes(x=ifelse(delta>.43,-.99,.99),hjust=ifelse(delta>.43,0,1),
                label=sprintf("p=%.3g; q=%.3g",p,q14)),size=3.15) +
  scale_y_continuous(breaks=tab$row,labels=tab$Gene,expand=expansion(add=.6)) +
  scale_x_continuous(limits=c(-1.05,1.05),breaks=seq(-1,1,.25),expand=c(0,0)) +
  labs(x="Cliff's δ for spatial change (IRR − REV)",y=NULL,title=heading) + base_theme
save_plot(g,2550,1950)
