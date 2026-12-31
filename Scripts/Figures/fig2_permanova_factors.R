# 中文稿图 2 · JDR Fig. S1 · 各因素 PERMANOVA
# 来自 make_report_figs.R 的第 2 图。按中文稿编号输出，使用论文版绘图设置。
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
meta$Age <- as.numeric(meta$Age); meta$DMFT <- as.numeric(meta$DMFT)
meta$Pain_hotcold <- ifelse(meta$Pain_to_hot_cold__stimuli=="Sensitivity to sweets and acids","Sweet/acid only",meta$Pain_to_hot_cold__stimuli)
theme_set(theme_bw(base_size=11))
M <- as.matrix(vegdist(spec, "bray"))
NPERM <- 999

# 单图绘制与导出
output <- file.path(outd, "fig2_permanova_factors.png")
pf <- c(HostID="hostid",Tooth_position="Tooth_position",Diagnosis="Diagnosis",Sampling_Location="Sampling_Location",
  Cavity_Location="Cavity_Location",Cold_test="Cold_test",Probing="Probing",Percussion="Percussion",
  Spontaneous_Pain="Spontaneous_Pain",Nocturnal_pain="Nocturnal_pain",Pain_hot_cold="Pain_hotcold",
  Smoking="Smooking",Gender="Gender",Anesthesia="infiltration_anesthesia",
  Anti_inflammatory="anti_inflammatory_medication",Painkiller="painkiller_tablet")
# 论文图中列示 18 个因素，两个 EPT 指标仅保留在完整分析表中。
pn <- c(Age="Age", DMFT="DMFT")
runf <- function(col,type){ v<-meta[[col]]; if(type=="num")v<-suppressWarnings(as.numeric(v)) else v<-factor(v)
  ok<-!is.na(v); vv<-if(type=="fac")droplevels(v[ok]) else v[ok]
  if((type=="fac"&&nlevels(vv)<2)||(type=="num"&&length(unique(vv))<2))return(tibble(R2=NA,p=NA))
  set.seed(1); a<-adonis2(as.dist(M[ok,ok])~vv,permutations=NPERM); tibble(R2=a$R2[1],p=a$`Pr(>F)`[1]) }
permf <- bind_rows(
  lapply(names(pf), function(n) cbind(Variable=n, runf(pf[n],"fac"))),
  lapply(names(pn), function(n) cbind(Variable=n, runf(pn[n],"num")))) %>%
  filter(!is.na(R2)) %>% arrange(R2) %>%
  mutate(Variable=factor(Variable,levels=Variable),
         Significance=ifelse(p<0.05,"S (p < 0.05)","NS"), plab=formatC(p,format="f",digits=3))
ph <- ggplot(permf, aes(1,Variable,fill=Significance)) + geom_tile(colour="white",linewidth=0.6) +
  geom_text(aes(label=plab),size=3) +
  scale_fill_manual(values=c("NS"="#D9D9D9","S (p < 0.05)"="#56B4E9")) +
  scale_x_continuous(expand=c(0,0)) + labs(x="Adonis p-value",y="Factor",fill="Significance") +
  theme_minimal(base_size=11) + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        panel.grid=element_blank(), legend.position="bottom")
pb <- ggplot(permf, aes(R2,Variable)) + geom_col(fill="grey30",width=0.78) +
  scale_x_continuous(expand=expansion(mult=c(0,0.05))) + labs(x=expression(Adonis~R^2),y=NULL) +
  theme_minimal(base_size=11) + theme(axis.text.y=element_blank(),panel.grid.major.y=element_blank(),panel.grid.minor=element_blank())
plot_out <- (ph | pb) + plot_layout(widths=c(1,2),guides="collect") & theme(legend.position="bottom")
ggsave(output, plot_out, width=8.6, height=6.4, dpi=150, bg="white")
message("Saved: ", output)
