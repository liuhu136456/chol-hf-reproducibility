#######################################################
# E-MTAB-6389 Step 0: 探针映射 + 临床数据提取
# 项目: CHOL_Acidosis_Study
# R版本: 4.5.3
#######################################################

library(biomaRt)
library(data.table)

cat("=== Step 0a: 读取E-MTAB-6389表达矩阵 ===\n")

# 读取表达矩阵（大文件，用fread加速）
expr_raw <- fread("D:/CHOL_Acidosis_Study/data/data_exp_icc.txt",
                  header = TRUE, sep = "\t", data.table = FALSE)

cat("表达矩阵维度:", dim(expr_raw), "\n")
cat("前5个探针ID:\n")
print(head(expr_raw[, 1], 5))
cat("样本数:", ncol(expr_raw) - 1, "\n")

# 第一列是探针ID
probe_ids <- expr_raw[, 1]
colnames(expr_raw)[1] <- "probe_id"

# 去除探针ID中的引号
expr_raw$probe_id <- gsub('"', '', expr_raw$probe_id)
colnames(expr_raw) <- gsub('"', '', colnames(expr_raw))

cat("\n=== Step 0b: 探针→Gene Symbol映射 ===\n")

# 使用biomaRt映射 Affymetrix HTA 2.0 探针
# 平台: A-GEOD-17585 = Clariom S Human / HTA 2.0
cat("正在连接biomaRt...\n")

# 尝试使用ENSEMBL Mart
ensembl <- tryCatch({
  useMart(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
}, error = function(e) {
  cat("ENSEMBL连接失败，尝试使用mirror...\n")
  useMart(biomart = "ensembl", dataset = "hsapiens_gene_ensembl",
          host = "https://www.ensembl.org")
})

# 取唯一探针ID
unique_probes <- unique(expr_raw$probe_id)
cat("唯一探针数:", length(unique_probes), "\n")

# 分批查询biomaRt（避免一次查询过多）
batch_size <- 50000
n_batches <- ceiling(length(unique_probes) / batch_size)
cat("分批数:", n_batches, "\n")

all_mapped <- data.frame()

for (i in 1:n_batches) {
  start_idx <- (i - 1) * batch_size + 1
  end_idx <- min(i * batch_size, length(unique_probes))
  batch_probes <- unique_probes[start_idx:end_idx]

  cat(sprintf("  批次 %d/%d: %d 探针...\n", i, n_batches, length(batch_probes)))

  # 去掉.hg.1后缀（biomaRt可能需要原始探针ID）
  batch_probes_clean <- gsub("\\.hg\\.\\d+$", "", batch_probes)

  mapped <- tryCatch({
    getBM(
      attributes = c("affy_hta_2_0", "hgnc_symbol", "ensembl_gene_id"),
      filters = "affy_hta_2_0",
      values = batch_probes_clean,
      mart = ensembl
    )
  }, error = function(e) {
    cat("  biomaRt查询失败，尝试用probe name...\n")
    # 尝试另一种filter
    getBM(
      attributes = c("affyhta20probesetname", "hgnc_symbol", "ensembl_gene_id"),
      filters = "affyhta20probesetname",
      values = batch_probes_clean,
      mart = ensembl
    )
  })

  if (nrow(mapped) > 0) {
    # 标记原始探针ID
    mapped$original_probe <- batch_probes[match(mapped[, 1], batch_probes_clean)]
    all_mapped <- rbind(all_mapped, mapped)
  }

  cat(sprintf("  已映射: %d\n", nrow(mapped)))
}

cat("\n总映射行数:", nrow(all_mapped), "\n")

# 清理映射结果
# 去掉没有Gene Symbol的行
all_mapped <- all_mapped[all_mapped$hgnc_symbol != "" & !is.na(all_mapped$hgnc_symbol), ]
cat("有Gene Symbol的映射:", nrow(all_mapped), "\n")

# 一个探针映射到多个基因 → 删除
probe_gene_count <- table(all_mapped$original_probe)
multi_gene_probes <- names(probe_gene_count[probe_gene_count > 1])
if (length(multi_gene_probes) > 0) {
  cat("一对多探针数:", length(multi_gene_probes), "→ 删除\n")
  all_mapped <- all_mapped[!all_mapped$original_probe %in% multi_gene_probes, ]
}

# 多个探针映射到同一基因 → 保留所有，后续取中位数
cat("清理后映射行数:", nrow(all_mapped), "\n")
cat("唯一基因数:", length(unique(all_mapped$hgnc_symbol)), "\n")

# 保存映射表
mapping_table <- all_mapped[, c("original_probe", "hgnc_symbol", "ensembl_gene_id")]
colnames(mapping_table) <- c("probe_id", "gene_symbol", "ensembl_gene_id")
write.csv(mapping_table, "D:/CHOL_Acidosis_Study/data/E-MTAB-6389_probe_mapping.csv", row.names = FALSE)
cat("映射表已保存: data/E-MTAB-6389_probe_mapping.csv\n")

cat("\n=== Step 0c: 表达矩阵探针→Gene Symbol ===\n")

# 将探针ID替换为Gene Symbol
expr_mapped <- expr_raw[expr_raw$probe_id %in% mapping_table$probe_id, ]
cat("映射后探针行数:", nrow(expr_mapped), "\n")

# 添加Gene Symbol列
expr_mapped <- merge(expr_mapped, mapping_table[, c("probe_id", "gene_symbol")],
                     by = "probe_id", all.x = TRUE)

# 去掉无Symbol的行
expr_mapped <- expr_mapped[!is.na(expr_mapped$gene_symbol) & expr_mapped$gene_symbol != "", ]
cat("有Gene Symbol的行数:", nrow(expr_mapped), "\n")

# 去掉probe_id列，以gene_symbol为行名
expr_mapped$probe_id <- NULL
expr_final <- expr_mapped

# 多个探针映射到同一基因 → 取中位数
gene_cols <- setdiff(colnames(expr_final), "gene_symbol")
expr_final <- aggregate(as.formula(paste(". ~ gene_symbol")),
                       data = expr_final[, c("gene_symbol", gene_cols)],
                       FUN = median)

cat("去重后基因数:", nrow(expr_final), "\n")

# 设置行名
rownames(expr_final) <- expr_final$gene_symbol
expr_final$gene_symbol <- NULL

# 分离肿瘤和正常样本
sample_types <- ifelse(grepl("G$", colnames(expr_final)) & !grepl("NT$", colnames(expr_final)),
                       "tumor", "normal")
table(sample_types)

cat("\n肿瘤样本数:", sum(sample_types == "tumor"), "\n")
cat("正常样本数:", sum(sample_types == "normal"), "\n")

# 保存完整表达矩阵
saveRDS(expr_final, "D:/CHOL_Acidosis_Study/data/processed/E-MTAB-6389_expr_symbol.RDS")
cat("表达矩阵已保存: data/processed/E-MTAB-6389_expr_symbol.RDS\n")

# 保存肿瘤/正常样本ID
tumor_samples <- colnames(expr_final)[sample_types == "tumor"]
normal_samples <- colnames(expr_final)[sample_types == "normal"]
writeLines(tumor_samples, "D:/CHOL_Acidosis_Study/data/processed/E-MTAB-6389_tumor_samples.txt")
writeLines(normal_samples, "D:/CHOL_Acidosis_Study/data/processed/E-MTAB-6389_normal_samples.txt")

cat("\n=== Step 0d: 提取临床数据 ===\n")

# 读取SDRF
sdrf <- read.table("D:/CHOL_Acidosis_Study/data/E-MTAB-6389.sdrf.txt",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   fill = TRUE, quote = "")

cat("SDRF行数:", nrow(sdrf), "\n")
cat("SDRF列数:", ncol(sdrf), "\n")

# 提取关键临床字段
clinical <- data.frame(
  sample_id = sdrf$Source.Name,
  disease = sdrf$Characteristics.disease.,
  organism_part = sdrf$Characteristics.organism.part.,
  sampling_site = sdrf$Factor.Value.sampling.site.,
  sex = sdrf$Characteristics.sex.,
  vascular_invasion = sdrf$Characteristics.vascular.invasion.,
  necrosis = sdrf$Characteristics.necrosis.detected.,
  alcohol = sdrf$Characteristics.alcohol.drinking.,
  infection = sdrf$Characteristics.infection.,
  cirrhosis = sdrf$Characteristics.cirrhosis.of.liver.,
  os_months = as.numeric(sdrf$Characteristics.overall.survival.),
  event_death = sdrf$Characteristics.event.death.,
  stringsAsFactors = FALSE
)

# 标记肿瘤/正常
clinical$sample_type <- ifelse(grepl("G$", clinical$sample_id) & !grepl("NT$", clinical$sample_id),
                               "tumor", "normal")

# 清理death event: 1=dead, 0=alive, NA=unknown
clinical$event_death[clinical$event_death == "NA"] <- NA
clinical$event_death <- as.integer(clinical$event_death)

cat("\n=== 临床数据汇总 ===\n")
cat("总样本数:", nrow(clinical), "\n")
cat("肿瘤样本:", sum(clinical$sample_type == "tumor"), "\n")
cat("正常样本:", sum(clinical$sample_type == "normal"), "\n")

# 肿瘤样本生存数据
tumor_clinical <- clinical[clinical$sample_type == "tumor", ]
cat("\n肿瘤样本生存数据:\n")
cat("  有OS数据:", sum(!is.na(tumor_clinical$os_months)), "\n")
cat("  有死亡事件:", sum(!is.na(tumor_clinical$event_death)), "\n")
cat("  死亡数(event=1):", sum(tumor_clinical$event_death == 1, na.rm = TRUE), "\n")
cat("  存活数(event=0):", sum(tumor_clinical$event_death == 0, na.rm = TRUE), "\n")

if (sum(!is.na(tumor_clinical$os_months)) > 0) {
  os_vals <- tumor_clinical$os_months[!is.na(tumor_clinical$os_months)]
  cat("  OS范围(月):", min(os_vals), "-", max(os_vals), "\n")
  cat("  OS中位数(月):", median(os_vals), "\n")
}

cat("\n=== 临床字段分布（肿瘤样本）===\n")
for (col in c("sex", "vascular_invasion", "necrosis", "cirrhosis")) {
  cat(sprintf("  %s: %s\n", col,
              paste(names(table(tumor_clinical[[col]])),
                    table(tumor_clinical[[col]]), sep = "=", collapse = ", ")))
}

# 保存临床数据
write.csv(clinical, "D:/CHOL_Acidosis_Study/data/processed/E-MTAB-6389_clinical.csv", row.names = FALSE)
cat("\n临床数据已保存: data/processed/E-MTAB-6389_clinical.csv\n")

# 保存肿瘤样本临床数据
write.csv(tumor_clinical, "D:/CHOL_Acidosis_Study/data/processed/E-MTAB-6389_tumor_clinical.csv", row.names = FALSE)
cat("肿瘤临床数据已保存: data/processed/E-MTAB-6389_tumor_clinical.csv\n")

cat("\n=== Step 0 完成 ===\n")
cat("输出文件:\n")
cat("  1. data/E-MTAB-6389_probe_mapping.csv (探针映射表)\n")
cat("  2. data/processed/E-MTAB-6389_expr_symbol.RDS (Gene Symbol表达矩阵)\n")
cat("  3. data/processed/E-MTAB-6389_clinical.csv (全样本临床数据)\n")
cat("  4. data/processed/E-MTAB-6389_tumor_clinical.csv (肿瘤样本临床数据)\n")
cat("  5. data/processed/E-MTAB-6389_tumor_samples.txt (肿瘤样本ID)\n")
cat("  6. data/processed/E-MTAB-6389_normal_samples.txt (正常样本ID)\n")
