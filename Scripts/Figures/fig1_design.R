# 中文稿图 1 · JDR Fig. 1 · 取样设计与完整性
# 来自 make_report_figs.R 的第 1 图。按中文稿编号输出，使用论文版绘图设置。
suppressPackageStartupMessages({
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

dx_lv <- c("Control_Tooth","Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis")
dz_lv <- c("Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis")
depth_lv <- c("Enamel_Layer","Dentin_Layer","Near_Pulp_Layer","Pulp_Layer")
meta$Diagnosis <- factor(meta$Diagnosis, levels=dx_lv)
meta$Sampling_Location <- factor(meta$Sampling_Location, levels=depth_lv)
meta$is_control <- meta$Diagnosis=="Control_Tooth"
hostdx <- meta %>% filter(!is_control) %>% distinct(hostid, Diagnosis) %>% rename(host_dx=Diagnosis)
meta$host_dx <- factor(hostdx$host_dx[match(meta$hostid, hostdx$hostid)], levels=dz_lv)
patient <- meta %>% distinct(hostid, .keep_all=TRUE)
dx_cols <- setNames(c("#0072B2","#E69F00","#CC79A7","#D55E00"), dx_lv)
theme_set(theme_bw(base_size=11))

# 单图绘制与导出
output <- file.path(outd, "fig1_design.png")
grid <- meta %>% mutate(slot2=factor(ifelse(is_control,"Control",as.character(Sampling_Location)),
            levels=c("Control",depth_lv))) %>% select(hostid, slot2, Diagnosis)
ho <- patient %>% arrange(host_dx, hostid) %>% pull(hostid)
full <- expand.grid(hostid=ho, slot2=c("Control",depth_lv)); full <- left_join(full, grid, by=c("hostid","slot2"))
full$hostid <- factor(full$hostid, levels=rev(ho))
plot_out <- ggplot(full, aes(slot2, hostid, fill=Diagnosis)) +
  geom_tile(colour="white", linewidth=0.4) +
  scale_fill_manual(values=dx_cols, na.value="grey88", na.translate=FALSE, breaks=dx_lv) +
  labs(x=NULL, y="Patient (hostid)", fill="Diagnosis") +
  theme_minimal(base_size=9) +
  theme(axis.text.x=element_text(angle=25,hjust=1), axis.text.y=element_text(size=5.5),
        panel.grid=element_blank(), legend.position="top")
ggsave(output, plot_out, width=8.5, height=6.6, dpi=150, bg="white")
message("Saved: ", output)
