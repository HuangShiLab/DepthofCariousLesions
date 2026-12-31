## Part C: 嵌套交叉验证 (10 repeats x 4 folds) —— 物种 & 基因家族
## 每一训练折内独立完成: 过滤 -> 特征排序(MW p) -> top-3 -> glm(binomial) -> 预测测试折
## 逐折保留收敛和边界标记。图 12 对同一重复中的 4 折 AUC 取平均。
suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(data.table); library(matrixStats)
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
spec_p <- t(as.matrix(ab))/100
mdz <- meta[!meta$Diagnosis=="Control_Tooth",]
teeth <- intersect(mdz$hostid[mdz$Sampling_Location=="Near_Pulp_Layer"],
                   mdz$hostid[mdz$Sampling_Location=="Dentin_Layer"])
dx <- mdz$Diagnosis[match(teeth, mdz$hostid)]
keep <- teeth[dx %in% c("Reversible_Pulpitis","Irreversible_Pulpitis")]
grp <- factor(dx[match(keep, teeth)], levels=c("Reversible_Pulpitis","Irreversible_Pulpitis"))
samp_dt <- as.character(sapply(keep, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Dentin_Layer"]))
samp_np <- as.character(sapply(keep, function(h) rownames(mdz)[mdz$hostid==h & mdz$Sampling_Location=="Near_Pulp_Layer"]))
nt <- length(keep); y <- as.integer(grp=="Irreversible_Pulpitis")

auc_of <- function(prob, yy) {
  r <- rank(prob); n1 <- sum(yy==1); n0 <- sum(yy==0)
  (sum(r[yy==1]) - n1*(n1+1)/2) / (n1*n0)
}

## 通用: 对给定样本集合与特征集, 计算 dCLR
## dl (检测限) 取自训练折的列最小非零值, 训练/测试块共用, 避免全零列产生 NA 与信息泄漏
dclr_for <- function(mat, s_dt, s_np, feats, dl) {   # mat: 样本x特征 (比例)
  X <- rbind(mat[s_dt, feats, drop=FALSE], mat[s_np, feats, drop=FALSE])
  # Vectorized multRepl for label=0, frac=0.65, z.delete=FALSE, no closure.
  # Each row uses its own total. CLR is invariant to row-wise rescaling.
  stopifnot(length(dl)==ncol(X), all(is.finite(dl)), all(dl>0), all(is.finite(X)), all(X>=0))
  Xr <- X
  for(i in seq_len(nrow(X))) {
    zero <- X[i,]==0
    imputed <- .65*dl[zero]
    remaining <- 1-sum(imputed)/sum(X[i,])
    if (!is.finite(remaining) || remaining<=0) stop("Invalid replacement mass in sample ",rownames(X)[i])
    Xr[i,zero] <- imputed/remaining
  }
  stopifnot(all(is.finite(Xr)), all(Xr > 0))
  CLR <- log(Xr / exp(rowMeans(log(Xr))))
  n <- length(s_dt)
  d <- CLR[(n+1):(2*n),,drop=FALSE] - CLR[1:n,,drop=FALSE]
  rownames(d) <- s_dt
  d
}

cv_once <- function(mat, min_mean, nfeat_keep=3, tag="") {
  folds <- list()
  for (g in levels(grp)) {
    idx <- which(grp==g)
    folds[[g]] <- split(sample(idx), rep(1:4, length.out=length(idx)))
  }
  converged <- boundary <- logical(4)
  aucs <- numeric(4); bal <- numeric(4); sel_feats <- list()
  for (f in 1:4) {
    te <- c(folds[[1]][[f]], folds[[2]][[f]])
    tr <- setdiff(seq_len(nt), te)
    tr_s_dt <- samp_dt[tr]; tr_s_np <- samp_np[tr]
    te_s_dt <- samp_dt[te]; te_s_np <- samp_np[te]
    ## 训练折内过滤
    pres_tr <- mat[tr_s_dt,] > 0 | mat[tr_s_np,] > 0
    ntr_teeth <- colSums(pres_tr)
    mean_tr <- (colSums(mat[tr_s_dt,]) + colSums(mat[tr_s_np,]))/(2*length(tr))
    feats <- colnames(mat)[ntr_teeth >= 0.2*length(tr) & mean_tr >= min_mean]
    if (length(feats) < nfeat_keep) stop("Too few features in training fold")
    Xtr <- mat[tr_s_dt, feats, drop=FALSE]
    nz <- Xtr[Xtr > 0]
    Xtr[Xtr == 0] <- Inf
    dl_tr <- matrixStats::colMins(Xtr)
    dl_tr[!is.finite(dl_tr)] <- min(nz)
    dtr <- dclr_for(mat, tr_s_dt, tr_s_np, feats, dl=dl_tr)
    dte <- dclr_for(mat, te_s_dt, te_s_np, feats, dl=dl_tr)
    ## 训练折内特征排序 (MW 近似 p, 与全扫描一致)
    irr <- grp[tr]=="Irreversible_Pulpitis"
    # 平均秩的列方差已包含并列秩校正。向量化计算 U 和标准误，避免逐列建表。
    rk <- matrixStats::colRanks(as.matrix(dtr), ties.method="average", preserveShape=TRUE)
    nx <- sum(irr); ny <- sum(!irr)
    U <- colSums(rk[irr, , drop=FALSE]) - nx*(nx+1)/2
    sg <- sqrt(nx*ny/(nx+ny) * matrixStats::colVars(rk))
    pv <- 2*pnorm(pmax(0, abs(U-nx*ny/2)-0.5)/sg, lower.tail=FALSE)
    pv[sg==0] <- 1
    names(pv) <- colnames(dtr)
    top3 <- names(sort(pv))[seq_len(nfeat_keep)]
    sel_feats[[length(sel_feats)+1]] <- top3
    df <- data.frame(dtr[, top3, drop=FALSE], y=y[tr], check.names=FALSE); names(df) <- c(top3, "y")
    fit <- suppressWarnings(glm(y ~ ., data=df, family=binomial))
    pr <- as.numeric(predict(fit, data.frame(dte[, top3, drop=FALSE], check.names=FALSE), type="response"))
    converged[f] <- fit$converged
    boundary[f] <- any(fitted(fit) < 10*.Machine$double.eps | fitted(fit) > 1-10*.Machine$double.eps)
    stopifnot(all(is.finite(pr)))
    aucs[f] <- auc_of(pr, y[te])
    pred <- as.integer(pr >= 0.5)
    sen <- mean(pred[y[te]==1] == 1); spe <- mean(pred[y[te]==0] == 0)
    bal[f] <- (sen + spe)/2
  }
  list(aucs=aucs, bal=bal, feats=sel_feats, converged=converged, boundary=boundary)
}

cat("=== 物种 nested CV (10x4, mean>=1e-5) ===\n")
set.seed(20251207)
sp_all <- lapply(1:10, function(r) cv_once(spec_p, 1e-5))
sp_auc <- unlist(lapply(sp_all, `[[`, "aucs")); sp_bal <- unlist(lapply(sp_all, `[[`, "bal"))
cat(sprintf("species AUC mean=%.3f range=[%.3f, %.3f]\n",
            mean(sp_auc, na.rm=TRUE), min(sp_auc, na.rm=TRUE), max(sp_auc, na.rm=TRUE)))
cat(sprintf("species balanced acc mean=%.3f\n", mean(sp_bal, na.rm=TRUE)))
sp_freq <- table(unlist(lapply(sp_all, `[[`, "feats")))
cat("species top selected features:\n"); print(head(sort(sp_freq, decreasing=TRUE), 6))

## 基因家族
cat("\n=== 基因家族 nested CV (10x4, mean>=1e-6) ===\n")
gene_path <- file.path(data_dir, "gene_family_feature_table_UniRef90_relab.tsv.gz")
if (!file.exists(gene_path)) gene_path <- sub("[.]gz$", "", gene_path)
if (!file.exists(gene_path)) stop("Missing UniRef90 input in ", data_dir)
if (endsWith(gene_path, ".gz") && !requireNamespace("R.utils", quietly=TRUE)) {
  stop("Install R.utils to read the gzip-compressed UniRef90 table.")
}
gf <- fread(gene_path, sep="\t",
            header=TRUE, showProgress=FALSE)
setnames(gf, 1, "feature")
gf[[1]] <- sub("^UniRef90_", "", gf[[1]])
M <- as.matrix(gf, rownames="feature"); dimnames(M) <- list(gf[[1]], colnames(gf)[-1])
# 只保留 56 样本, 转置为 样本x特征
mat_g <- t(M[, c(samp_dt, samp_np)])
rm(M, gf); invisible(gc())
set.seed(20251207)
gf_all <- lapply(1:10, function(r) cv_once(mat_g, 1e-6))
gf_auc <- unlist(lapply(gf_all, `[[`, "aucs")); gf_bal <- unlist(lapply(gf_all, `[[`, "bal"))
cat(sprintf("gene-family AUC mean=%.3f range=[%.3f, %.3f]\n",
            mean(gf_auc, na.rm=TRUE), min(gf_auc, na.rm=TRUE), max(gf_auc, na.rm=TRUE)))
cat(sprintf("gene-family balanced acc mean=%.3f\n", mean(gf_bal, na.rm=TRUE)))
gf_freq <- table(unlist(lapply(gf_all, `[[`, "feats")))
cat("gene top selected features:\n"); print(head(sort(gf_freq, decreasing=TRUE), 6))
saveRDS(list(sp_auc=sp_auc, sp_bal=sp_bal, gf_auc=gf_auc, gf_bal=gf_bal,
             sp_freq=sp_freq, gf_freq=gf_freq), "Results/rerun/paired/dclr_cv.rds")
for (runs in list(sp_all, gf_all)) {
  bad <- sum(!unlist(lapply(runs, `[[`, "converged")))
  if (bad > 0) warning(bad," of 40 logistic fits failed to converge. See the fold-level table for Fig. 12.")
}
cat("\nPart C done.\n")
