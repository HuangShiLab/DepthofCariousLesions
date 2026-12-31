# Helpers for the paired figures. Analysis scripts are sourced from raw inputs on
# each run. No archived CSV, RDS, image or manuscript number supplies plot values.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
run_analysis <- function(part) {
  file <- switch(part, A="partA_species_dclr.R", B="partB_genefam_dclr.R", C="partC_nested_cv.R")
  wd <- setwd(root)
  on.exit(setwd(wd))
  e <- new.env(parent=environment(run_analysis))
  message("Recomputing ", file, " from Data/ ...")
  log <- capture.output(sys.source(file.path("Scripts", "paired_dclr_reimplementation", file), envir=e))
  stopifnot(length(e$grp)==28L, identical(as.integer(table(e$grp)), c(8L,20L)),
            length(unique(c(e$samp_dt,e$samp_np)))==56L)
  e
}
ink <- "#262626"
dx <- c(REV="#0072B2", IRR="#D55E00")
fmt <- function(x) formatC(x, digits=3, format="g", flag="#", width=1)
base_theme <- theme_classic(base_size=12, base_family="sans") +
  theme(axis.line=element_line(linewidth=.52, colour=ink),
        axis.ticks=element_line(linewidth=.46, colour=ink),
        axis.ticks.length=grid::unit(2,"mm"),
        axis.text=element_text(colour=ink, size=11),
        axis.title=element_text(colour=ink, size=12),
        plot.title=element_text(colour=ink, size=12, hjust=.5),
        plot.margin=margin(9,9,8,9), legend.title=element_blank(), legend.key.height=grid::unit(5,"mm"))
save_plot <- function(g, w, h) {
  ggsave(output, g, device=ragg::agg_png, width=w, height=h, units="px", dpi=300,
         bg="white", limitsize=FALSE)
  message("Saved: ",output)
}
save_table <- function(df, suffix="") {
  csv <- file.path(root, "Results","rerun","PlotData")
  dir.create(csv,recursive=TRUE,showWarnings=FALSE)
  write.csv(df,file.path(csv,paste0(tools::file_path_sans_ext(basename(output)),suffix,".csv")),
            row.names=FALSE)
}

# Shared panels for species and UniRef90. Statistics are calculated before the
# top 15 are selected. The heatmap caps colours only, not the exported values.
candidate_panels <- function(D, grp, tests, title, width) {
  D <- as.matrix(D)
  stopifnot(ncol(D)==nrow(tests), identical(colnames(D),tests$feature), all(is.finite(D)))
  tests <- tests[order(tests$p, tests$feature),]
  tab <- head(tests,15)
  save_table(tab,"_effects")
  ix <- order(grp,rownames(D))
  mat <- D[ix,tab$feature,drop=FALSE]
  save_table(data.frame(tooth=rownames(mat), group=c("REV","IRR")[as.integer(grp[ix])],
                        mat,check.names=FALSE),"_matrix")
  tab$row <- rev(seq_len(nrow(tab)))
  long <- data.frame(tooth=rep(seq_len(nrow(mat)),times=ncol(mat)),
                     row=rep(tab$row,each=nrow(mat)),value=as.vector(mat))
  g1 <- ggplot(long,aes(tooth,row,fill=value)) + geom_tile() +
    geom_vline(xintercept=sum(grp==levels(grp)[1])+.5,linewidth=.6) +
    scale_fill_gradientn(colours=rev(RColorBrewer::brewer.pal(11,"RdBu")),
                         limits=c(-5,5),oob=scales::squish,breaks=seq(-4,4,2),
                         name="ΔCLR (deep − shallow)",
                         guide=guide_colourbar(title.position="right",
                            title.theme=element_text(angle=90,hjust=.5),
                            barwidth=grid::unit(5,"mm"),barheight=grid::unit(130,"mm"))) +
    scale_y_continuous(breaks=tab$row, labels=tab$feature,expand=c(0,0)) +
    scale_x_continuous(breaks=NULL,expand=c(0,0)) +
    labs(title="A  Individual within-tooth changes",x="REV teeth   |   IRR teeth",y=NULL) +
    base_theme + theme(axis.line=element_blank(),axis.text.y=element_text(size=10.5),
                       legend.title=element_text(size=11),legend.position="right")
  tab$txt <- sprintf("p=%.2g; q=%.2g",tab$p,tab$q)
  g2 <- ggplot(tab,aes(delta,row)) +
    geom_vline(xintercept=0,colour="grey75",linewidth=.34) +
    geom_point(colour="#777777",size=3) +
    geom_text(aes(label=txt,x=ifelse(delta>0,-1.05,1.05),hjust=ifelse(delta>0,0,1)),size=2.85) +
    scale_x_continuous(limits=c(-1.1,1.1),breaks=seq(-1,1,.5),expand=c(0,0)) +
    scale_y_continuous(breaks=tab$row,labels=NULL,limits=c(.5,15.5),expand=c(0,0)) +
    labs(title="B  Effect direction",x="Cliff's δ (IRR − REV)",y=NULL) + base_theme
  save_plot(g1 + g2 + plot_layout(widths=c(1.34,1)) +
              plot_annotation(title=title,theme=theme(plot.title=element_text(face="bold",size=15,hjust=.5))),
            width,2198)
}
