# 中文稿图 3 · JDR Fig. 2 · PCoA 与个体轨迹
# 来自 make_report_figs.R 的第 3 图。按中文稿编号输出，使用论文版绘图设置。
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
dx_cols <- setNames(c("#0072B2","#E69F00","#CC79A7","#D55E00"), dx_lv)
slot_shapes <- c("Control Tooth"=15,"Enamel_Layer"=16,"Dentin_Layer"=17,"Near_Pulp_Layer"=18,"Pulp_Layer"=8)
theme_set(theme_bw(base_size=11))
bc <- vegdist(spec, "bray")
pco <- cmdscale(bc,k=2,eig=TRUE); ve <- round(100*pco$eig/sum(pco$eig[pco$eig>0]),1)
pc <- tibble(PCo1=pco$points[,1], PCo2=pco$points[,2], slot=meta$slot, hostid=meta$hostid,
             host_dx=meta$host_dx, Diagnosis=meta$Diagnosis)

# 单图绘制与导出
output <- file.path(outd, "fig3_pcoa_traj.png")
pc_path <- pc %>% arrange(hostid, as.integer(slot))
plot_out <- ggplot(pc, aes(PCo1,PCo2)) +
  stat_ellipse(aes(fill=Diagnosis,group=Diagnosis), geom="polygon", alpha=0.10, colour=NA, level=0.95) +
  geom_path(data=pc_path, aes(group=hostid), colour="grey80", linewidth=0.3) +
  geom_point(aes(colour=Diagnosis, shape=slot), size=1.9) +
  scale_colour_manual(values=dx_cols, name="Diagnosis") + scale_fill_manual(values=dx_cols, name="Diagnosis") +
  scale_shape_manual(values=slot_shapes, name="Sampling location") +
  guides(colour=guide_legend(order=1),fill=guide_legend(order=1),shape=guide_legend(order=2)) +
  labs(x=sprintf("PCo1 (%.1f%%)",ve[1]), y=sprintf("PCo2 (%.1f%%)",ve[2])) +
  theme(legend.position="right", legend.text=element_text(size=8))
ggsave(output, plot_out, width=7.8, height=5.2, dpi=150, bg="white")
message("Saved: ", output)
