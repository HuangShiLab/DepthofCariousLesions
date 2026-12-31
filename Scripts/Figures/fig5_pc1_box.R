# 中文稿图 5 · JDR Fig. S2 · PCo1 与取样层位
# 来自 make_report_figs.R 的第 4 图。按中文稿编号输出，使用论文版绘图设置。
suppressPackageStartupMessages({
  library(vegan)
  library(dplyr)
  library(ggplot2)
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
dz_lv <- c("Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis")
depth_lv <- c("Enamel_Layer","Dentin_Layer","Near_Pulp_Layer","Pulp_Layer")
slot_lv <- c("Control Tooth", depth_lv)
meta$Diagnosis <- factor(meta$Diagnosis, levels=dx_lv)
meta$Sampling_Location <- factor(meta$Sampling_Location, levels=depth_lv)
meta$is_control <- meta$Diagnosis=="Control_Tooth"
meta$slot <- factor(ifelse(meta$is_control,"Control Tooth",as.character(meta$Sampling_Location)), levels=slot_lv)
hostdx <- meta %>% filter(!is_control) %>% distinct(hostid, Diagnosis) %>% rename(host_dx=Diagnosis)
meta$host_dx <- factor(hostdx$host_dx[match(meta$hostid, hostdx$hostid)], levels=dz_lv)
slot_cols <- c("Control Tooth"="#1B9E77","Enamel_Layer"="#FDD0A2","Dentin_Layer"="#FDAE6B","Near_Pulp_Layer"="#E6550D","Pulp_Layer"="#A63603")
theme_set(theme_bw(base_size=11))
bc <- vegdist(spec, "bray")
pco <- cmdscale(bc,k=2,eig=TRUE); ve <- round(100*pco$eig/sum(pco$eig[pco$eig>0]),1)
pc <- tibble(PCo1=pco$points[,1], PCo2=pco$points[,2], slot=meta$slot, hostid=meta$hostid,
             host_dx=meta$host_dx, Diagnosis=meta$Diagnosis)

# 单图绘制与导出
output <- file.path(outd, "fig5_pc1_box.png")
set.seed(1); hoff <- tibble(hostid=unique(pc$hostid), off=runif(n_distinct(pc$hostid),-0.15,0.15))
pcb <- pc %>% left_join(hoff,by="hostid") %>% mutate(xpos=as.integer(slot), xj=xpos+off)
plot_out <- ggplot(pcb, aes(xpos,PCo1)) +
  geom_line(aes(x=xj,group=hostid),colour="grey80",linewidth=0.3) +
  geom_boxplot(aes(group=xpos),fill=NA,colour="grey35",width=0.55,outlier.shape=NA) +
  geom_point(aes(x=xj,colour=slot),size=1,alpha=0.85) +
  facet_wrap(~host_dx) + scale_colour_manual(values=slot_cols,name="Sampling location") +
  scale_x_continuous(breaks=1:5, labels=c("Control\nTooth","Enamel","Dentin","Near-\nPulp","Pulp")) +
  labs(x=NULL, y=sprintf("PCo1 (%.1f%%)",ve[1])) +
  theme(axis.text.x=element_text(size=7), legend.position="top", legend.text=element_text(size=7))
ggsave(output, plot_out, width=9, height=4, dpi=150, bg="white")
message("Saved: ", output)
