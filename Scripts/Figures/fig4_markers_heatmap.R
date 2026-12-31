# 中文稿图 4 · JDR Fig. 3 · 诊断组差异物种热图
# 来自 make_report_figs.R 的第 6 图。按中文稿编号输出，使用论文版绘图设置。
suppressPackageStartupMessages({
  library(crossRanger)
  library(RColorBrewer)
  library(pheatmap)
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
meta$Diagnosis <- factor(meta$Diagnosis, levels=dx_lv)
dx_cols <- setNames(c("#0072B2","#E69F00","#CC79A7","#D55E00"), dx_lv)
foreach::registerDoSEQ()

# 单图绘制与导出
output <- file.path(outd, "fig4_markers_heatmap.png")
keep <- colMeans(spec>0) >= 0.10
set.seed(1); bg4 <- BetweenGroup.test(spec[,keep], meta$Diagnosis, p.adj.method="BH", q_cutoff=0.2)
bg4 <- bg4[order(bg4$non.param.test_p.adj),]
tsp <- rownames(bg4)[1:30]
hm <- sapply(levels(meta$Diagnosis), function(g) colMeans(spec[meta$Diagnosis==g, tsp, drop=FALSE]))
rownames(hm) <- gsub("^s__","",tsp)
ann <- data.frame(Group=factor(levels(meta$Diagnosis),levels=levels(meta$Diagnosis))); rownames(ann) <- levels(meta$Diagnosis)
pheatmap(log10(hm+1e-4), scale="row", cluster_cols=FALSE, annotation_col=ann,
         annotation_colors=list(Group=dx_cols), color=colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
         fontsize_row=7, fontsize_col=10, border_color=NA, angle_col=45,
         filename=output, width=7.5, height=7)
message("Saved: ", output)
