## Part A: 同牙配对 ΔCLR 分析重实现（物种水平）
## 零值替换: zCompositions::multRepl; CLR; ΔCLR=CLR(近髓)-CLR(浅层牙本质)
## 目标复现: 252物种 | 符号翻转p=0.0002 | BC中位数0.281/0.377 p=0.381 δ=0.225 |
##           ΔCLR PERMANOVA R2=0.030 p=0.776 | D.pneumosintes p=0.00148 δ=0.788 q=0.373
suppressPackageStartupMessages({
  library(vegan); library(dplyr); library(tidyr); library(tibble)
  library(zCompositions)
})
set.seed(20251207)
data_dir <- "Data"
stopifnot(dir.exists(data_dir))
dir.create("Results/rerun/paired", recursive=TRUE, showWarnings=FALSE)
dz_levels <- c("Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis")
depth_levels <- c("Enamel_Layer","Dentin_Layer","Near_Pulp_Layer","Pulp_Layer")

## ---- load species table (same cleaning as goals 1-2) ----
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
spec <- t(as.matrix(ab))   # samples x species, relab %
meta$Diagnosis <- factor(meta$Diagnosis,
  levels=c("Control_Tooth","Deep_Caries","Reversible_Pulpitis","Irreversible_Pulpitis"))
meta$Sampling_Location <- factor(meta$Sampling_Location, levels=depth_levels)

## ---- paired subset: REV/IRR teeth with both Dentin & Near-Pulp ----
mdz <- droplevels(meta[!meta$Diagnosis=="Control_Tooth",])
get_teeth <- function(d1, d2) {
  h1 <- mdz$hostid[mdz$Sampling_Location==d1]; h2 <- mdz$hostid[mdz$Sampling_Location==d2]
  intersect(h1, h2)
}
teeth_np_dt <- get_teeth("Near_Pulp_Layer","Dentin_Layer")
dx_np_dt <- droplevels(mdz$Diagnosis[match(teeth_np_dt, mdz$hostid)])
keep_teeth <- teeth_np_dt[dx_np_dt %in% c("Reversible_Pulpitis","Irreversible_Pulpitis")]
grp <- droplevels(dx_np_dt[match(keep_teeth, teeth_np_dt)]); names(grp) <- keep_teeth
cat("teeth:", length(keep_teeth), " (REV:", sum(grp=="Reversible_Pulpitis"),
    " IRR:", sum(grp=="Irreversible_Pulpitis"), ") target 28=8+20\n")
samp_dt <- as.character(sapply(keep_teeth, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Dentin_Layer"]))
samp_np <- as.character(sapply(keep_teeth, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Near_Pulp_Layer"]))
n_smp <- length(samp_dt) + length(samp_np)
cat("samples:", n_smp, "(target 56)\n\n")

## ---- helpers ----
cliff_delta <- function(x, y) { # x=IRR, y=REV
  nx <- length(x); ny <- length(y)
  r <- rank(c(x,y)); rx <- r[seq_along(x)]
  U <- sum(rx) - nx*(nx+1)/2
  2*U/(nx*ny) - 1
}
mw_p <- function(x, y, exact=TRUE) wilcox.test(x, y, exact=exact)$p.value

## ---- [1] Bray-Curtis shift magnitude per tooth (full composition) ----
bc_pair <- sapply(seq_along(keep_teeth), function(i)
  as.matrix(vegan::vegdist(rbind(spec[samp_dt[i],], spec[samp_np[i],]), "bray"))[1,2])
names(bc_pair) <- keep_teeth
rev_bc <- bc_pair[grp=="Reversible_Pulpitis"]; irr_bc <- bc_pair[grp=="Irreversible_Pulpitis"]
cat("[BC] medians: REV =", round(median(rev_bc),3), " IRR =", round(median(irr_bc),3),
    " (target 0.281 / 0.377)\n")
cat("[BC] MW p =", sprintf("%.3f", mw_p(irr_bc, rev_bc)), " (target 0.381)   Cliff's d =",
    sprintf("%.3f", cliff_delta(irr_bc, rev_bc)), " (target 0.225)\n")
set.seed(20251207)
B <- 10000
boot_d <- replicate(B, {
  cliff_delta(sample(irr_bc, replace=TRUE), sample(rev_bc, replace=TRUE)) })
ci <- quantile(boot_d, c(.025,.975))
cat("[BC] Cliff's d bootstrap 95% CI: [", round(ci[1],3), ",", round(ci[2],3), "]\n\n")

## ---- layer-pair sensitivity (fig8B) ----
cat("[sensitivity] IRR-REV median BC diff per layer pair:\n")
for (pr in list(c("Near_Pulp_Layer","Dentin_Layer"), c("Enamel_Layer","Near_Pulp_Layer"),
                c("Enamel_Layer","Dentin_Layer"), c("Pulp_Layer","Enamel_Layer"))) {
  th <- get_teeth(pr[1], pr[2])
  th <- th[droplevels(mdz$Diagnosis[match(th, mdz$hostid)]) %in% c("Reversible_Pulpitis","Irreversible_Pulpitis")]
  if (length(th)==0) next
  gg <- droplevels(mdz$Diagnosis[match(th, mdz$hostid)])
  s1 <- sapply(th, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location==pr[1]])
  s2 <- sapply(th, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location==pr[2]])
  dd <- sapply(seq_along(th), function(i) as.matrix(vegan::vegdist(rbind(spec[s1[i],],spec[s2[i],]),"bray"))[1,2])
  m_irr <- median(dd[gg=="Irreversible_Pulpitis"]); m_rev <- median(dd[gg=="Reversible_Pulpitis"])
  cat(sprintf("  %-12s->%-12s nRev=%2d nIrr=%2d  IRR-REV median diff = %+.3f\n",
      gsub("_Layer","",pr[2]), gsub("_Layer","",pr[1]), sum(gg=="Reversible_Pulpitis"),
      sum(gg=="Irreversible_Pulpitis"), m_irr - m_rev))
}
cat("\n")

## ---- [2] species filter -> target 252 ----
spec_p <- spec / 100                   # proportions (sum to 1 per sample)
pres <- spec_p > 0
i_dt <- match(samp_dt, rownames(spec_p)); i_np <- match(samp_np, rownames(spec_p))
nt <- length(keep_teeth)
n_teeth <- colSums(pres[i_dt,] | pres[i_np,])        # teeth in which feature detected (either site)
n_samp56 <- colSums(pres[i_dt,]) + colSums(pres[i_np,])
mean_56 <- (colSums(spec_p[i_dt,]) + colSums(spec_p[i_np,])) / (2*nt)
meandt  <- colSums(spec_p[i_dt,]) / nt
for (variant in c("A", "B", "C", "D")) {
  if (variant=="A") sel <- which(n_teeth >= 0.2*nt & mean_56 >= 1e-5)
  if (variant=="B") sel <- which(n_samp56 >= 0.2*(2*nt) & mean_56 >= 1e-5)
  if (variant=="C") sel <- which(n_teeth >= 0.2*nt & meandt >= 1e-5)
  if (variant=="D") sel <- which(n_samp56 >= 0.2*(2*nt) & meandt >= 1e-5)
  cat(sprintf("[filter %s] n = %d\n", variant, length(sel)))
}

## use variant A as primary
sel <- which(n_teeth >= 0.2*nt & mean_56 >= 1e-5)
cat("\n[filter] primary variant A ->", length(sel), "species (target 252)\n")
sp_sel <- colnames(spec)[sel]

## ---- [3] multRepl + CLR + dCLR ----
X <- rbind(spec_p[samp_dt, sp_sel, drop=FALSE], spec_p[samp_np, sp_sel, drop=FALSE])
Xr <- zCompositions::multRepl(X, label=0, z.delete=FALSE)   # 不删除任何样本/特征
CLR <- log(Xr / exp(rowMeans(log(Xr))))        # centered log-ratio per sample
dCLR <- CLR[seq_along(samp_np) + length(samp_np), , drop=FALSE] -
        CLR[seq_along(samp_np), , drop=FALSE]
dCLR <- as.matrix(dCLR)  # 矩阵运算避免逐列转换，保留原始置换与检验顺序
rownames(dCLR) <- keep_teeth
cat("[CLR] done; dCLR dim:", nrow(dCLR), "x", ncol(dCLR), "\n")

## ---- [4] sign-flip permutation test (all teeth) ----
set.seed(20251207)
nflip <- 9999
T_obs_raw <- sum(colMeans(dCLR)^2)
z <- sweep(dCLR, 2, apply(dCLR,2,sd), "/")
T_obs_z <- sum(colMeans(z)^2)
perm_raw <- numeric(nflip); perm_z <- numeric(nflip)
for (b in seq_len(nflip)) {
  f <- sample(c(-1,1), nrow(dCLR), replace=TRUE)
  perm_raw[b] <- sum(colMeans(sweep(dCLR,1,f,`*`))^2)
  perm_z[b]   <- sum(colMeans(sweep(z,1,f,`*`))^2)
}
cat("[sign-flip] T raw: p =", sprintf("%.4f", mean(perm_raw >= T_obs_raw)),
    "  T standardized: p =", sprintf("%.4f", mean(perm_z >= T_obs_z)), " (target 0.0002)\n\n")

## ---- [5] PERMANOVA on dCLR vectors ----
set.seed(20251207)
ad <- adonis2(dist(dCLR, "euclid") ~ grp, permutations=9999)
cat("[PERMANOVA] R2 =", round(ad$R2[1],3), " p =", ad$`Pr(>F)`[1], " (target 0.030 / 0.776)\n\n")

## ---- [6] per-species MW + Cliff's d, BH ----
pv <- apply(dCLR, 2, function(v) mw_p(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"], exact=TRUE))
dl <- apply(dCLR, 2, function(v) cliff_delta(v[grp=="Irreversible_Pulpitis"], v[grp=="Reversible_Pulpitis"]))
qBH <- p.adjust(pv, "BH")
res <- tibble(Species=gsub("^s__","",sp_sel), p=pv, delta=dl, q=qBH) %>% arrange(p)
cat("[species] n tested:", nrow(res), " (target 252);  n p<0.05:", sum(res$p<0.05), "\n")
cat("[species] top 10:\n"); print(head(res, 10))
dp <- res[grepl("Dialister_pneumosintes", res$Species),]
cat("\n[D. pneumosintes] p =", sprintf("%.5f", dp$p), " (target 0.00148)  d =",
    sprintf("%.3f", dp$delta), " (target 0.788)  q =", sprintf("%.3f", dp$q), " (target 0.373)\n")

write.csv(res, "Results/rerun/paired/dclr_species_retest.csv", row.names=FALSE)
saveRDS(list(teeth=keep_teeth, grp=grp, dCLR=dCLR, samp_dt=samp_dt, samp_np=samp_np,
             bc_pair=bc_pair), "Results/rerun/paired/dclr_partA.rds")
cat("\nPart A done.\n")
