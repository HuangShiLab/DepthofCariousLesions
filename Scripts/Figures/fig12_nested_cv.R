# 中文稿图 12 · JDR Fig. S8 · 原始数据复算版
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

output <- file.path(outd, "fig12_nested_cv.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("C")
# One point represents the mean of four held-out fold AUCs in a single repeat.
folds <- function(runs, model) {
  do.call(rbind, lapply(seq_along(runs), function(i) {
    z <- runs[[i]]
    data.frame(model=model, iteration=i, fold=seq_along(z$aucs), auc=z$aucs,
               balanced_accuracy=z$bal, converged=z$converged, boundary=z$boundary,
               selected=vapply(z$feats,paste,character(1),collapse="|"))
  }))
}
cv <- rbind(folds(a$sp_all,"Species"),folds(a$gf_all,"UniRef90"))
stopifnot(nrow(cv)==80, all(is.finite(cv$auc)), all(cv$auc>=0 & cv$auc<=1))
save_table(cv,"_folds")
avg <- aggregate(auc ~ model + iteration, cv, mean)
save_table(avg,"_repeats")
frequencies <- function(tab,model) {
  ids <- order(-as.numeric(tab), names(tab))
  data.frame(model=model, feature=sub("^s__","",names(tab)[ids]),
             n=as.numeric(tab)[ids], fraction=as.numeric(tab)[ids]/sum(cv$model==model))
}
freq <- rbind(frequencies(a$sp_freq,"Species"), frequencies(a$gf_freq,"UniRef90"))
save_table(freq,"_selection")
top <- do.call(rbind, lapply(split(freq, freq$model),head,6))
top$label <- factor(top$feature, levels=rev(top$feature))
pal <- c(Species="#66B2D8", UniRef90="#C8931A")
g1 <- ggplot(avg, aes(model,auc,fill=model)) +
  geom_boxplot(width=.73,outlier.shape=NA,linewidth=.36,colour="#454545") +
  geom_hline(yintercept=.5,linetype=2,colour="#888888") +
  geom_point(position=position_jitter(width=.11,height=0,seed=7),size=1.3,alpha=.72) +
  scale_fill_manual(values=pal,guide="none") +
  labs(x=NULL,y="AUC",title="A  Nested-CV AUC (10 repeats × 4 folds)") + base_theme
g2 <- ggplot(top,aes(fraction,label,fill=model)) + geom_col(width=.73) +
  scale_fill_manual(values=pal) + scale_x_continuous(expand=expansion(mult=c(0,.05))) +
  scale_y_discrete(labels=function(x) vapply(x,function(z)
    if(nchar(z)>33) sub("^(.{12,29}_)","\\1\n",z) else z,character(1))) +
  labs(x="Fraction of training folds selected",y=NULL,title="B  Feature-selection stability") +
  base_theme + theme(legend.position="inside",legend.position.inside=c(.98,.02),
                     legend.justification=c(1,0),axis.text.y=element_text(size=9))
bad <- sapply(names(pal),function(g) sum(cv$model==g & !cv$converged))
note <- sprintf("Non-converged logistic fits retained: species %d/40, UniRef90 %d/40. Interpret AUCs with caution.",bad[1],bad[2])
save_plot(g1 + g2 + plot_layout(widths=c(1,1)) +
            plot_annotation(caption=note,theme=theme(plot.caption=element_text(size=9,hjust=.5,colour=ink))),
          3450,1500)
