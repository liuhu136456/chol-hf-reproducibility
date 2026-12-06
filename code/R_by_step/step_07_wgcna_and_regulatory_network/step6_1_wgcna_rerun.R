#!/usr/bin/env Rscript
## Step 6.1 重跑（修正版）：真实软阈值选择 + 模块构建
## 与原 step6_1_wgcna_25pct.R 输入/过滤/流程完全一致，仅两点修改：
##   1) 用 pickSoftThreshold 计算真实 signed R2，并按标准自动选择 power
##      （第一个满足 signedR2>=0.8 且 slope<=-0.9；无则取最大 R2）
##   2) 软阈值图用真实数据绘制，删除硬编码 "R2=0.92"
## 输出：默认写入 D:/CHOL_Acidosis_Study/results/step6（与 step6_2/3/4_5 兼容）
## 运行前请先备份原 results/step6 目录（见步骤 0）。

library(data.table)
library(ggplot2)
library(WGCNA)
library(dynamicTreeCut)

options(stringsAsFactors = FALSE)
try(enableWGCNAThreads(), silent = TRUE)
set.seed(42)

out_dir <- "D:/CHOL_Acidosis_Study/results/step6"
start_time <- Sys.time()

## 1. 读取数据（与原脚本一致）
expr_icgc <- fread("D:/CHOL_Acidosis_Study/data/processed/gse89749_gene_expr.csv")
expr_mat <- as.matrix(expr_icgc[, -1, with = FALSE])
rownames(expr_mat) <- expr_icgc$gene

hf_icgc <- fread("D:/CHOL_Acidosis_Study/results/step3/step3_HF_score_ICGC.csv")
common_samples <- intersect(colnames(expr_mat), hf_icgc$sample_id)
expr_mat <- expr_mat[, common_samples, drop = FALSE]

setkey(hf_icgc, sample_id)
traits <- data.frame(
  HF_score = hf_icgc[common_samples, HF],
  HS = hf_icgc[common_samples, z_HS],
  FS = hf_icgc[common_samples, z_FS]
)
rownames(traits) <- common_samples

cross_genes <- c("ATF3","CDKN1A","FOS","HMOX1","HSPA5","JUN","LDHA","MT1E","PDK1","PKLR")

## 2. 数据准备: top 25% 方差（与原脚本一致）
var_genes <- apply(expr_mat, 1, var, na.rm = TRUE)
mean_genes <- rowMeans(expr_mat, na.rm = TRUE)
keep <- (mean_genes > median(mean_genes)) &
        (var_genes > quantile(var_genes, 0.75, na.rm = TRUE))
expr_wgcna <- expr_mat[keep, ]
datExpr <- t(expr_wgcna)
cat("保留基因:", nrow(expr_wgcna), "/", nrow(expr_mat),
    "| 样本:", nrow(datExpr), "\n")

## 3. 真实软阈值选择（signed 网络，power 1-20）
cat("\n3. pickSoftThreshold (networkType=signed)...\n")
powers <- c(1:20)
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = "signed", verbose = 3)
fit <- sft$fitIndices
fit$signedR2 <- -sign(fit$slope) * fit$SFT.R.sq

fit_out <- data.frame(
  Power = fit$Power,
  R_squared = fit$signedR2,
  Slope = fit$slope,
  Mean_k = fit$mean.k.,
  Meets_R2_0.8 = fit$signedR2 >= 0.8,
  Meets_R2_0.85 = fit$signedR2 >= 0.85,
  Meets_R2_0.90 = fit$signedR2 >= 0.90
)
print(fit_out, row.names = FALSE)
fwrite(fit_out, file.path(out_dir, "step6_softthreshold_fit_25pct.csv"))

## 自动选择：第一个 signedR2>=0.8 且 slope<=-0.9，否则取最大 signedR2
valid_idx <- which(fit$signedR2 >= 0.8 & fit$slope <= -0.9)
if (length(valid_idx) > 0) {
  softPower <- fit$Power[valid_idx[1]]
  sel_reason <- sprintf("first power with signedR2>=0.8 and slope<=-0.9 (R2=%.3f)",
                        fit$signedR2[valid_idx[1]])
} else {
  softPower <- fit$Power[which.max(fit$signedR2)]
  sel_reason <- sprintf("no power met R2>=0.8; used max signedR2 (R2=%.3f)",
                        max(fit$signedR2))
}
cat("\n选定 softPower =", softPower, "| 依据:", sel_reason, "\n")
cat("  power=6 的 signedR2 =", round(fit$signedR2[fit$Power == 6], 3),
    "（原稿件误写 0.92，勿再使用）\n")

## 4. 邻接矩阵 + TOM（与原脚本一致）
cat("\n4. 计算邻接矩阵 (power=", softPower, ")...\n", sep = "")
pearson_cor <- stats::cor(datExpr, use = "pairwise.complete.obs")
adj_mat <- ((1 + pearson_cor) / 2)^softPower
diag(adj_mat) <- 1

cat("5. 计算 TOM（约 7 分钟）...\n")
tom_start <- Sys.time()
tom_sim <- WGCNA::TOMsimilarity(adj_mat, TOMType = "unsigned")
cat("   TOM 完成，耗时:",
    round(as.numeric(Sys.time() - tom_start, units = "secs"), 1), "秒\n")

## 5. 聚类 + 动态切割 + 合并（与原脚本一致）
dissTOM <- 1 - tom_sim
geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
  deepSplit = 2, pamRespectsDendro = FALSE, minClusterSize = 30)
dynamicColors <- labels2colors(dynamicMods)

MEList <- moduleEigengenes(datExpr, colors = dynamicColors)
MEs <- MEList$eigengenes
merge <- mergeCloseModules(datExpr, dynamicColors, cutHeight = 0.25, verbose = 0)
mergedColors <- merge$colors
mergedMEs <- merge$newMEs

mod_tab <- table(mergedColors)
cat("\n6. 模块构建完成；模块数（不含 grey）:",
    length(mod_tab) - 1, "\n")
for (m in names(mod_tab)[names(mod_tab) != "grey"]) {
  cat("    ", m, ":", mod_tab[m], "genes\n")
}

module_genes <- data.table(gene = colnames(datExpr), module = mergedColors)

## 6. 模块-性状相关
moduleTraitCor <- WGCNA::cor(mergedMEs, traits, use = "p")
moduleTraitP <- corPvalueStudent(moduleTraitCor, nrow(datExpr))
module_trait_dt <- data.table(Module = rownames(moduleTraitCor))
for (tr in colnames(moduleTraitCor)) {
  module_trait_dt[[paste0(tr, "_cor")]] <- moduleTraitCor[, tr]
  module_trait_dt[[paste0(tr, "_p")]] <- moduleTraitP[, tr]
}
fwrite(module_trait_dt, file.path(out_dir, "step6_module_trait_correlation_25pct.csv"))

hf_cor <- moduleTraitCor[, "HF_score"]
hf_p <- moduleTraitP[, "HF_score"]
key_raw <- names(hf_cor)[abs(hf_cor) > 0.3 & hf_p < 0.05]
key_mods <- gsub("^ME", "", key_raw)
if (length(key_mods) == 0) {
  key_raw <- names(hf_cor)[abs(hf_cor) > 0.2 & hf_p < 0.05]
  key_mods <- gsub("^ME", "", key_raw)
}
cat("\n7. 关键模块 (|r(HF)|>0.3 & P<0.05):", length(key_mods), "\n")
for (i in seq_along(key_mods)) {
  cat("    ", key_mods[i], ": r(HF)=", signif(hf_cor[key_raw[i]], 3),
      ", P=", signif(hf_p[key_raw[i]], 3), "\n")
}

## 7. 交叉基因归属 + 模块基因列表（与原脚本一致，供 step6_2/3 使用）
mod_assign <- module_genes[gene %in% cross_genes][order(module, gene)]
fwrite(mod_assign, file.path(out_dir, "step6_cross_genes_module_assignment_25pct.csv"))
for (mod in unique(mergedColors)) {
  if (mod == "grey") next
  fwrite(data.table(gene = module_genes[module == mod, gene]),
         file.path(out_dir, paste0("step6_module_", mod, "_genes_25pct.csv")))
}

## 8. 真实软阈值图（替换原硬编码 0.92 图）
pdf(file.path(out_dir, "step6_wgcna_softthreshold_25pct.pdf"),
    width = 8, height = 4)
par(mfrow = c(1, 2))
plot(fit$Power, fit$signedR2, type = "n", xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     main = "Scale Independence", ylim = c(-1, 1))
text(fit$Power, fit$signedR2, labels = fit$Power, cex = 0.8, col = "grey40")
abline(h = 0.8, col = "red", lty = 2); abline(h = 0.85, col = "orange", lty = 2)
points(softPower, fit$signedR2[fit$Power == softPower],
       col = "red", pch = 19, cex = 1.8)
text(softPower, fit$signedR2[fit$Power == softPower] + 0.06,
     paste0("power=", softPower, "\nR2=",
            round(fit$signedR2[fit$Power == softPower], 3)), col = "red", cex = 0.8)
plot(fit$Power, fit$mean.k., type = "n", xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", main = "Mean Connectivity")
text(fit$Power, fit$mean.k., labels = fit$Power, cex = 0.8, col = "grey40")
points(softPower, fit$mean.k.[fit$Power == softPower], col = "red", pch = 19, cex = 1.8)
dev.off()
png(file.path(out_dir, "step6_wgcna_softthreshold_25pct.png"),
    width = 1600, height = 800, res = 200)
par(mfrow = c(1, 2))
plot(fit$Power, fit$signedR2, type = "n", xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     main = "Scale Independence", ylim = c(-1, 1))
text(fit$Power, fit$signedR2, labels = fit$Power, cex = 0.8, col = "grey40")
abline(h = 0.8, col = "red", lty = 2); abline(h = 0.85, col = "orange", lty = 2)
points(softPower, fit$signedR2[fit$Power == softPower],
       col = "red", pch = 19, cex = 1.8)
text(softPower, fit$signedR2[fit$Power == softPower] + 0.06,
     paste0("power=", softPower, "\nR2=",
            round(fit$signedR2[fit$Power == softPower], 3)), col = "red", cex = 0.8)
plot(fit$Power, fit$mean.k., type = "n", xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", main = "Mean Connectivity")
text(fit$Power, fit$mean.k., labels = fit$Power, cex = 0.8, col = "grey40")
points(softPower, fit$mean.k.[fit$Power == softPower], col = "red", pch = 19, cex = 1.8)
dev.off()

cat("\n==== Step 6.1 重跑完成 ====\n")
cat("选定 power:", softPower, "| 总耗时:",
    round(as.numeric(Sys.time() - start_time, units = "mins"), 2), "分钟\n")
cat("输出目录:", out_dir, "\n")
