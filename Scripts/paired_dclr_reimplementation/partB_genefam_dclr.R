## Part B: 基因家族 ΔCLR 重实现 + 零值替换变体诊断
## 诊断: 用固定伪计数替换 multRepl, 看 D. pneumosintes 是否精确命中 p=0.00148/δ=0.788
## 目标复现: 58,379 基因家族通过过滤 | G9YET4 p=0.0207 q14=0.199 | G9YHY6 p=0.0307 |
##           P62593 被过滤 | 全扫描无 BH q<0.05
suppressPackageStartupMessages({
  library(vegan); library(dplyr); library(tibble); library(data.table); library(zCompositions)
})
set.seed(20251207)
data_dir <- "Data"
stopifnot(dir.exists(data_dir))
dir.create("Results/rerun/paired", recursive=TRUE, showWarnings=FALSE)
depth_levels <- c("Enamel_Layer","Dentin_Layer","Near_Pulp_Layer","Pulp_Layer")

ab <- read.delim(file.path(data_dir,"LU_merged_abundance_table_species.txt"), sep="\t",
                 skip=1, check.names=FALSE, stringsAsFactors=FALSE, quote="")
colnames(ab) <- trimws(gsub("\r","",colnames(ab)))
ab[[1]] <- trimws(gsub("\r","",ab[[1]])); rownames(ab) <- ab[[1]]; ab[[1]] <- NULL
ab <- ab[!rownames(ab) %in% c("Others","UNCLASSIFIED"),,drop=FALSE]
ab[] <- lapply(ab, function(x) suppressWarnings(as.numeric(x))); ab[is.na(ab)] <- 0
meta <- read.delim(file.path(data_dir,"metadata.txt"), sep="\t", check.names=FALSE,
                   stringsAsFactors=FALSE, quote="")
colnames(meta) <- trimws(gsub("\r","",colnames(meta)))
meta[] <- lapply(meta, function(x) trimws(gsub("\r","",as.character(x))))
meta[] <- lapply(meta, function(x) ifelse(x %in% c("","NA","na","N/A"), NA, x))
shared <- intersect(colnames(ab), meta$Sample_id)
meta <- meta[match(shared, meta$Sample_id),]; rownames(meta) <- meta$Sample_id
ab <- ab[, shared]; ab <- sweep(ab,2,colSums(ab),"/")*100; ab[is.na(ab)] <- 0
spec <- t(as.matrix(ab)); spec_p <- spec/100
mdz <- meta[!meta$Diagnosis=="Control_Tooth",]
teeth <- intersect(mdz$hostid[mdz$Sampling_Location=="Near_Pulp_Layer"],
                   mdz$hostid[mdz$Sampling_Location=="Dentin_Layer"])
dx <- mdz$Diagnosis[match(teeth, mdz$hostid)]
keep <- teeth[dx %in% c("Reversible_Pulpitis","Irreversible_Pulpitis")]
grp <- factor(dx[match(keep, teeth)], levels=c("Reversible_Pulpitis","Irreversible_Pulpitis"))
samp_dt <- as.character(sapply(keep, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Dentin_Layer"]))
samp_np <- as.character(sapply(keep, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Near_Pulp_Layer"]))
nt <- length(keep)

cliff <- function(x, y) { nx<-length(x); r<-rank(c(x,y)); U<-sum(r[seq_len(nx)])-nx*(nx+1)/2; 2*U/(nx*length(y))-1 }

## ---------- 零值替换变体诊断 (物种水平, 目标: D.p p=0.00148, δ=0.788) ----------
cat("=== 诊断: 零值替换变体 vs D.pneumosintes 统计量 ===\n")
pres <- spec_p > 0
i_dt <- match(samp_dt, rownames(spec_p)); i_np <- match(samp_np, rownames(spec_p))
n_teeth <- colSums(pres[i_dt,] | pres[i_np,])
mean_56 <- (colSums(spec_p[i_dt,])+colSums(spec_p[i_np,]))/(2*nt)
sel <- which(n_teeth >= 0.2*nt & mean_56 >= 1e-5)
sp_sel <- colnames(spec_p)[sel]
X <- rbind(spec_p[samp_dt, sp_sel], spec_p[samp_np, sp_sel])
run_variant <- function(X, name) {
  Xr <- X
  if (name == "multRepl") Xr <- zCompositions::multRepl(X, label=0, z.delete=FALSE)
  else { Xr[X==0] <- as.numeric(name); Xr <- Xr/rowSums(Xr) }
  CLR <- log(Xr / exp(rowMeans(log(Xr))))
  dC <- CLR[(nt+1):(2*nt),,drop=FALSE] - CLR[1:nt,,drop=FALSE]; rownames(dC) <- keep
  pv <- apply(dC, 2, function(v) wilcox.test(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"], exact=TRUE)$p.value)
  dl <- apply(dC, 2, function(v) cliff(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"]))
  k <- grep("Dialister_pneumosintes", colnames(dC))
  cat(sprintf("  %-14s D.p: p=%.5f d=%.3f\n", name, pv[k], dl[k]))
}
run_variant(X, "multRepl")
for (pc in c(1e-6, 1e-5, 0.5)) run_variant(X, as.character(pc))

## ---------- 基因家族表 ----------
cat("\n=== Part B: 基因家族 ===\n")
gene_path <- file.path(data_dir, "gene_family_feature_table_UniRef90_relab.tsv.gz")
if (!file.exists(gene_path)) gene_path <- sub("[.]gz$", "", gene_path)
if (!file.exists(gene_path)) stop("Missing UniRef90 input in ", data_dir)
if (endsWith(gene_path, ".gz") && !requireNamespace("R.utils", quietly=TRUE)) {
  stop("Install R.utils to read the gzip-compressed UniRef90 table.")
}
gf <- fread(gene_path, sep="\t",
            header=TRUE, na.strings=NULL, showProgress=FALSE)
setnames(gf, 1, "feature")
gf[[1]] <- sub("^UniRef90_", "", gf[[1]])
feat <- gf[[1]]
M <- as.matrix(gf, rownames="feature"); dimnames(M) <- list(feat, colnames(gf)[-1])
cat("features:", nrow(M), " cols:", ncol(M), "\n")
subs <- intersect(c(samp_dt, samp_np), colnames(M))
cat("matched samples:", length(subs), "/56\n")
Mp <- M[, subs]                                # 特征 x 样本 (比例)
pres_g <- Mp > 0
j_dt <- match(samp_dt, subs); j_np <- match(samp_np, subs)
nt2 <- nt
n_teeth_g <- rowSums(pres_g[, j_dt] | pres_g[, j_np])   # 每特征出现在几颗牙
n_samp_g <- rowSums(pres_g)
mean_g <- (rowSums(Mp[, j_dt, drop=FALSE]) + rowSums(Mp[, j_np, drop=FALSE]))/(2*nt)
meandt_g <- rowSums(Mp[, j_dt, drop=FALSE])/nt
cat("n teeth>=6:", sum(n_teeth_g >= 0.2*nt2), "  mean>=1e-6:", sum(mean_g >= 1e-6),
    "  both:", sum(n_teeth_g >= 0.2*nt2 & mean_g >= 1e-6), "\n")
sel_g <- which(n_teeth_g >= 0.2*nt2 & mean_g >= 1e-6)
cat("gene families passing filter:", length(sel_g), " (target 58379)\n")

## 14 个候选基因家族
cand <- c("G9YET4","G9YHY6","R5SQC8","A0A3D5K761","E0NW56","F2M211","A0A378H7A1",
          "Q5FHT1","A0A143QSM7","A0A0U0XQ57","A0A0D1A6H9","C2ESJ0","C7XVX0","P62593")
pass <- cand %in% rownames(Mp)[sel_g]
cat("candidates passing filter:", sum(pass), "/", length(cand),
    "  filtered out:", paste(cand[!pass], collapse=","), " (target: P62593)\n")
cand_ok <- cand[pass]

Xg <- t(Mp[sel_g, c(j_dt, j_np), drop=FALSE])      # 56 样本 x 特征
Xgr <- zCompositions::multRepl(Xg, label=0, z.delete=FALSE)
CLRg <- log(Xgr / exp(rowMeans(log(Xgr))))
dCg <- CLRg[(nt+1):(2*nt),,drop=FALSE] - CLRg[1:nt,,drop=FALSE]; rownames(dCg) <- keep
pv_g <- apply(dCg[, cand_ok, drop=FALSE], 2, function(v)
  wilcox.test(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"], exact=TRUE)$p.value)
dl_g <- apply(dCg[, cand_ok, drop=FALSE], 2, function(v)
  cliff(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"]))
q14 <- p.adjust(pv_g, "BH")
tab <- tibble(Gene=cand_ok, p=pv_g, delta=dl_g, q14=q14) %>% arrange(p)
cat("\n[candidates re-test] (fig10 target: G9YET4 0.0207/0.575/0.199; G9YHY6 0.0307/0.538/0.199)\n")
print(tab, n=15)

## 全扫描: 无 BH q<0.05
cat("\n[full scan] MW (approx) on", length(sel_g), "features...\n")
irr <- grp=="Irreversible_Pulpitis"; rev <- grp=="Reversible_Pulpitis"
rg <- apply(dCg, 2, function(v) rank(c(v[irr], v[rev])))
nx <- sum(irr); ny <- sum(rev)
pv_scan <- apply(rg, 2, function(rr) {
  U <- sum(rr[seq_len(nx)]) - nx*(nx+1)/2
  ties <- length(rr) - length(unique(rr))
  mu <- nx*ny/2
  if (ties == 0) sg <- sqrt(nx*ny*(nx+ny+1)/12)
  else {
    # tie-corrected variance
    t <- table(rr); sg <- sqrt(nx*ny/12 * ((nx+ny+1) - sum(t^3-t)/((nx+ny)*(nx+ny-1))))
  }
  2*pnorm((abs(U-mu)-0.5)/sg, lower.tail=FALSE)
})
q_scan <- p.adjust(pv_scan, "BH")
cat("min BH q over scan:", sprintf("%.4f", min(q_scan)), " (target: none < 0.05)\n")
cat("n p<0.001:", sum(pv_scan<0.001, na.rm=TRUE), "  n unadjusted p<0.05:", sum(pv_scan<0.05, na.rm=TRUE), "\n")
top_scan <- tibble(Gene=colnames(dCg), p=pv_scan, q=q_scan) %>% arrange(p) %>% head(10)
cat("top 10 by p:\n"); print(top_scan)
write.csv(tab, "Results/rerun/paired/dclr_genefam_cand_retest.csv", row.names=FALSE)
write.csv(top_scan, "Results/rerun/paired/dclr_genefam_top_scan.csv", row.names=FALSE)
cat("\nPart B done.\n")
