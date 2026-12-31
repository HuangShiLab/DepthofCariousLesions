# 中文稿图 8 · JDR Fig. S4 · 原始数据复算版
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

output <- file.path(outd, "fig8_dclr_direction.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("A")
pc <- prcomp(a$dCLR,center=TRUE,scale.=FALSE)
ve <- 100*pc$sdev[1:2]^2/sum(pc$sdev^2)
scores <- data.frame(tooth=a$keep_teeth,group=factor(c("REV","IRR")[as.integer(a$grp)],levels=names(dx)),
                     pc$x[,1:2])
save_table(scores,"_scores")
save_table(data.frame(percent_PC1=ve[1],percent_PC2=ve[2],R2=a$ad$R2[1],p=a$ad[["Pr(>F)"]][1]),"_permanova")
# Resample teeth independently within each diagnosis for the median difference.
layer_pair <- function(outer,inner,label) {
  m <- a$mdz
  m <- m[m$Diagnosis %in% levels(a$grp),]
  site <- function(z) {
    u <- m[m$Sampling_Location==paste0(z,"_Layer"),]
    stopifnot(!anyDuplicated(u$hostid))
    setNames(rownames(u),u$hostid)
  }
  s <- site(outer); t <- site(inner)
  id <- intersect(names(s),names(t))
  d <- vapply(id,function(h) as.numeric(vegdist(a$spec[c(s[h],t[h]),],"bray")),numeric(1))
  irr <- m$Diagnosis[match(id,m$hostid)]=="Irreversible_Pulpitis"
  x <- d[irr]; y <- d[!irr]
  boot <- replicate(10000,median(sample(x,replace=TRUE))-median(sample(y,replace=TRUE)))
  data.frame(pair=label,nRev=length(y),nIrr=length(x),diff=median(x)-median(y),
             lo=unname(quantile(boot,.025)),hi=unname(quantile(boot,.975)),p=a$mw_p(x,y))
}
set.seed(20251207)
tab <- rbind(layer_pair("Dentin","Near_Pulp","shallow-dentin to near-pulp"),
             layer_pair("Enamel","Near_Pulp","enamel to near-pulp"),
             layer_pair("Enamel","Dentin","enamel to dentin"),
             layer_pair("Enamel","Pulp","enamel to pulp"))
save_table(tab,"_layers")
tab$row <- 4:1
g1 <- ggplot(scores,aes(PC1,PC2,colour=group)) +
  geom_hline(yintercept=0,colour="grey85",linewidth=.3) +
  geom_vline(xintercept=0,colour="grey85",linewidth=.3) +
  geom_point(size=2.6,alpha=.9) +
  scale_colour_manual(values=dx,labels=sprintf("%s (n=%d)",c("Reversible","Irreversible"),table(scores$group))) +
  scale_y_continuous(expand=expansion(mult=c(.04,.19))) +
  annotate("text",x=-Inf,y=Inf,hjust=-.04,vjust=1.2,size=3.5,
           label=sprintf("PERMANOVA R²=%.3f, p=%.3f",a$ad$R2[1],a$ad[["Pr(>F)"]][1])) +
  labs(title="A  Direction of within-tooth change",x=sprintf("Delta-PC1 (%.1f%%)",ve[1]),
       y=sprintf("Delta-PC2 (%.1f%%)",ve[2])) + base_theme +
  theme(legend.position="bottom",legend.text=element_text(size=9))
g2 <- ggplot(tab,aes(diff,row)) + geom_vline(xintercept=0,colour="grey70",linewidth=.35) +
  geom_errorbarh(aes(xmin=lo,xmax=hi),height=.12,colour="grey50") +
  geom_point(size=3,colour=c("#006D5B",rep("grey50",3))) +
  geom_text(aes(label=sprintf("p=%.3g",p)),nudge_y=-.18,size=3.2) +
  scale_y_continuous(breaks=tab$row,labels=tab$pair,limits=c(.5,4.5),expand=c(0,0)) +
  labs(x="Median distance difference (IRR − REV)",y=NULL,title="B  Layer-pair sensitivity analysis") + base_theme
save_plot(g1 + g2,3600,1560)
