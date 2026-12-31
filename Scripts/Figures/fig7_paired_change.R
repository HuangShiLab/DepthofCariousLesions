# 中文稿图 7 · JDR Fig. S3 · 原始数据复算版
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

output <- file.path(outd, "fig7_paired_change.png")
source(file.path(root, "Scripts", "paired_dclr_reimplementation", "plot_helpers.R"), local=TRUE)
a <- run_analysis("A")
# PCoA of the 56 samples. The denominator is the sum of positive eigenvalues.
distances <- vegdist(a$spec[c(a$samp_dt,a$samp_np),], "bray")
ord <- cmdscale(distances,k=2,eig=TRUE)
ve <- 100*ord$eig[1:2]/sum(ord$eig[ord$eig>0])
pts <- ord$points
# Eigenvector signs are arbitrary. Orient extreme scores as in the manuscript.
for (k in 1:2) if (sign(pts[which.max(abs(pts[,k])),k])!=c(1,-1)[k]) pts[,k] <- -pts[,k]
pairs <- data.frame(tooth=a$keep_teeth,group=factor(c("REV","IRR")[as.integer(a$grp)],levels=names(dx)),
                    x=pts[a$samp_dt,1],y=pts[a$samp_dt,2],x2=pts[a$samp_np,1],y2=pts[a$samp_np,2],
                    distance=unname(a$bc_pair))
pv <- a$mw_p(a$irr_bc,a$rev_bc)
effect <- a$cliff_delta(a$irr_bc,a$rev_bc)
save_table(pairs)
save_table(data.frame(PCo1_percent=ve[1],PCo2_percent=ve[2],REV=median(a$rev_bc),IRR=median(a$irr_bc),
               p=pv,delta=effect,lower=a$ci[1],upper=a$ci[2]),"_summary")
g1 <- ggplot(pairs,aes(x,y,colour=group)) +
  geom_segment(aes(xend=x2,yend=y2),linewidth=.27,alpha=.6,
               arrow=grid::arrow(type="closed",length=grid::unit(2.4,"mm"),angle=27)) +
  geom_point(shape=21,fill="white",size=2,stroke=.75) +
  scale_colour_manual(values=dx,guide="none") +
  labs(x=sprintf("PCo1 (%.1f%%)",ve[1]),y=sprintf("PCo2 (%.1f%%)",ve[2]),
       title="A  Within-tooth outer-to-inner trajectories") + base_theme
g2 <- ggplot(pairs,aes(group,distance,fill=group)) +
  geom_boxplot(width=.44,alpha=.25,outlier.shape=NA,linewidth=.35) +
  geom_point(shape=21,stroke=.1,size=2.3,alpha=.9,
             position=position_jitter(width=.10,height=0,seed=42)) +
  scale_fill_manual(values=dx,guide="none") +
  scale_x_discrete(labels=sprintf("%s\n(n=%d)",names(dx),as.integer(table(pairs$group)))) +
  scale_y_continuous(expand=expansion(mult=c(.04,.19))) +
  annotate("text",x=.45,y=Inf,vjust=1.2,hjust=0,size=3.5,
           label=sprintf("MW p=%.3f    Cliff's δ=%.3f",pv,effect)) +
  labs(x=NULL,y="Bray–Curtis distance",title="B  Shift magnitude per tooth") + base_theme
save_plot(g1 + g2 + plot_layout(widths=c(1.35,1)) +
            plot_annotation(title="Paired shallow-dentin-to-near-pulp microbiome change",
              theme=theme(plot.title=element_text(face="bold",size=15,hjust=.5))),3600,1560)
