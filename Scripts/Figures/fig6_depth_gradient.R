# 中文稿图 6 · JDR Fig. 4 · 深度与群落差异、多样性
# 来自 make_report_figs.R 的第 5 图。按中文稿编号输出，使用论文版绘图设置。
suppressPackageStartupMessages({
  library(vegan)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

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

# 依照原脚本的样本交集及顺序匹配临床信息。
ab <- read.delim(file.path(data_dir, "LU_merged_abundance_table_species.txt"),
                 sep = "\t", skip = 1, check.names = FALSE, quote = "")
colnames(ab) <- trimws(gsub("\r", "", colnames(ab)))
meta <- read.delim(file.path(data_dir, "metadata.txt"),
                   sep = "\t", check.names = FALSE, quote = "")
colnames(meta) <- trimws(gsub("\r", "", colnames(meta)))
meta[] <- lapply(meta, function(x) trimws(gsub("\r", "", as.character(x))))
meta[] <- lapply(meta, function(x) ifelse(x %in% c("", "NA", "na", "N/A"), NA, x))
sh <- intersect(colnames(ab)[-1], meta$Sample_id)
stopifnot(length(sh) > 0)
meta <- meta[match(sh, meta$Sample_id), ]
rownames(meta) <- meta$Sample_id

# 去除 Others，以每份样本的剩余丰度总和归一化到 100%。
rownames(ab) <- trimws(gsub("\r", "", ab[[1]]))
ab[[1]] <- NULL
ab <- ab[rownames(ab) != "Others", sh, drop = FALSE]
ab[] <- lapply(ab, as.numeric)
ab[is.na(ab)] <- 0
ab <- sweep(ab, 2, colSums(ab), "/") * 100
ab[is.na(ab)] <- 0
spec <- t(as.matrix(ab))
spec <- spec[, colSums(spec) > 0, drop = FALSE]
stopifnot(identical(rownames(spec), rownames(meta)))

dx_lv <- c("Control_Tooth","Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis")
depth_lv <- c("Enamel_Layer","Dentin_Layer","Near_Pulp_Layer","Pulp_Layer")
meta$Diagnosis <- factor(meta$Diagnosis, levels=dx_lv)
meta$Sampling_Location <- factor(meta$Sampling_Location, levels=depth_lv)
meta$is_control <- meta$Diagnosis=="Control_Tooth"
slot_cols <- c("Control Tooth"="#1B9E77","Enamel_Layer"="#FDD0A2","Dentin_Layer"="#FDAE6B","Near_Pulp_Layer"="#E6550D","Pulp_Layer"="#A63603")
theme_set(theme_bw(base_size=11))
M <- as.matrix(vegdist(spec, "bray"))

# 原脚本在绘制深度图前为每名受试者抽取一次横向偏移。
# 保留该随机序列，使本图的散点位置与原版一致，无需先运行图 5。
set.seed(1)
invisible(runif(n_distinct(meta$hostid), -0.15, 0.15))

# 单图绘制与导出
output <- file.path(outd, "fig6_depth_gradient.png")
dzi <- !meta$is_control; sdz <- spec[dzi,]; mdz <- droplevels(meta[dzi,])
ctrl_name <- setNames(rownames(meta)[meta$is_control], meta$hostid[meta$is_control])
dctrl <- sapply(rownames(mdz), function(s){ cn<-ctrl_name[as.character(mdz[s,"hostid"])]; if(!is.na(cn)) M[s,cn] else NA })
dd <- tibble(Depth=mdz$Sampling_Location, d=dctrl) %>% filter(!is.na(d))
kwd <- kruskal.test(d~Depth, dd)$p.value
dsum <- dd %>% group_by(Depth) %>% summarise(m=mean(d), se=sd(d)/sqrt(n()), .groups="drop")
pA <- ggplot(dsum, aes(as.integer(Depth),m)) + geom_line(colour="grey40") +
  geom_errorbar(aes(ymin=m-se,ymax=m+se),width=0.12) + geom_point(aes(colour=Depth),size=3) +
  scale_colour_manual(values=slot_cols[depth_lv], guide="none") +
  scale_x_continuous(breaks=1:4, labels=gsub("_Layer","",depth_lv)) +
  annotate("text",x=1,y=max(dsum$m),hjust=0,label=sprintf("KW p = %.2g",kwd),size=3) +
  labs(x=NULL, y="Bray-Curtis to own healthy tooth", title="Divergence from healthy control")
ash <- tibble(Depth=mdz$Sampling_Location, Shannon=diversity(sdz,"shannon"))
kws <- kruskal.test(Shannon~Depth, ash)$p.value
pB <- ggplot(ash, aes(Depth,Shannon,fill=Depth)) + geom_boxplot(outlier.shape=NA,width=0.62,alpha=0.9) +
  geom_jitter(width=0.15,size=0.5,alpha=0.4) + scale_fill_manual(values=slot_cols[depth_lv],guide="none") +
  scale_x_discrete(labels=gsub("_Layer","",depth_lv)) +
  annotate("text",x=0.7,y=max(ash$Shannon),hjust=0,label=sprintf("KW p = %.2g",kws),size=3) +
  labs(x=NULL, title="Diversity along depth")
plot_out <- (pA | pB) + plot_layout(widths=c(1,1))
ggsave(output, plot_out, width=9, height=3.8, dpi=150, bg="white")
message("Saved: ", output)
