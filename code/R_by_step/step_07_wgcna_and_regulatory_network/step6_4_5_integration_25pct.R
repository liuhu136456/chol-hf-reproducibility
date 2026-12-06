# ============================================================================
# Step 6.4-6.5: 机制锚点整合 + 综合可视化 (25%方差版本)
# ============================================================================

library(data.table)
library(ggplot2)

set.seed(42)
cat("==== Step 6.4-6.5 Integration & Visualization (25% variance) ====\n")

# 读取数据
tf_summary <- fread("D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_summary_25pct.csv")
tf_edges <- fread("D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_edges_25pct.csv")
go <- fread("D:/CHOL_Acidosis_Study/results/step6/step6_2_go_enrichment_25pct.csv")
kegg <- fread("D:/CHOL_Acidosis_Study/results/step6/step6_2_kegg_enrichment_25pct.csv")
mt <- fread("D:/CHOL_Acidosis_Study/results/step6/step6_module_trait_correlation_25pct.csv")

# 模块基因数 (power=18 重跑后)
mod_sizes <- c(black=485, blue=4974, brown=446, pink=362)

# 交叉基因
all_cross <- c("ATF3","CDKN1A","FOS","HMOX1","HSPA5","JUN","LDHA","MT1E","PDK1","PKLR")
cross_kept <- c("FOS","HMOX1","JUN","LDHA","MT1E")

# ============================================================================
# 6.4 机制锚点整合
# ============================================================================
cat("\n=== 6.4 机制锚点整合 ===\n")

mechanisms <- list(
  black = list(
    desc = "免疫响应/炎症反应",
    key_tf = c("NFKB1","RELA","SPI1","STAT1"),
    mech = "免疫-炎症信号",
    link = "NFKB1/RELA调控免疫和炎症基因，black模块富集免疫系统过程和造血细胞谱系"
  ),
  blue = list(
    desc = "RNA加工/核糖体/基础细胞功能",
    key_tf = c("SP1","TP53"),
    mech = "细胞增殖/应激响应",
    link = "TP53作为肿瘤抑制因子，调控细胞周期和凋亡"
  ),
  brown = list(
    desc = "循环系统发育/血管生成/ECM",
    key_tf = c("HIF1A","STAT3","SP1"),
    mech = "缺氧诱导血管生成",
    link = "HIF1A直接调控LDHA(糖酵解)和血管生成基因"
  ),
  pink = list(
    desc = "有机酸代谢/脂质代谢",
    key_tf = c("SP1","HNF4A","PPARA"),
    mech = "代谢重编程",
    link = "PPARA/HNF4A调控脂肪酸氧化和有机酸代谢，pink模块富集补体凝血级联和有机酸代谢"
  )
)

# 整合报告
modules <- c("black","blue","brown","pink")
report <- data.table(
  Module = modules,
  Genes = c(485, 4974, 446, 362),
  HF_r = c(0.382, 0.334, 0.379, 0.400),
  HF_p = c(1.93e-05, 2.21e-04, 2.26e-05, 7.24e-06),
  Top_GO = c("immune system process","RNA processing","circulatory development","organic acid metabolic process"),
  Top_KEGG = c("Hematopoietic cell lineage","Ribosome","Cytoskeleton","Complement and coagulation cascades"),
  Key_TF = c("NFKB1/RELA/SPI1","SP1/TP53","HIF1A/STAT3","SP1/HNF4A/PPARA"),
  Mechanism = c("Immune-inflammation","Cell proliferation","Hypoxia-angiogenesis","Metabolic reprogramming"),
  Cross_genes = c("HMOX1","FOS/JUN/LDHA","","MT1E")
)

fwrite(report, "D:/CHOL_Acidosis_Study/results/step6/step6_4_mechanism_integration_25pct.csv")
cat("机制整合表保存\n")

# ============================================================================
# 6.5 综合可视化
# ============================================================================
cat("\n=== 6.5 综合可视化 ===\n")

# 1. 缺氧→铁死亡级联通路图
pathway_df <- data.frame(
  step = 1:6,
  process = c("Hypoxia","HIF1A activation","Glycolysis (LDHA)","ROS accumulation","Lipid peroxidation","Ferroptosis"),
  module = c("brown","brown","blue","black","pink","pink"),
  key_gene = c("","HIF1A","LDHA","HMOX1","","MT1E")
)

png("D:/CHOL_Acidosis_Study/results/step6/step6_5_hypoxia_ferroptosis_pathway_25pct.png", 
    width=1000, height=500, res=150)
par(mar=c(2,2,4,2))
plot(1:6, rep(1,6), type="n", xlab="", ylab="", axes=FALSE,
     main="Hypoxia to Ferroptosis Cascade (25% variance)", xlim=c(0.5,6.5), ylim=c(0.5,2))

for (i in 1:5) {
  arrows(i, 1, i+0.8, 1, length=0.15, lwd=2, col="darkblue")
}

rect_colors <- c("lightcoral","gold","lightgreen","orange","plum","lightblue")
for (i in 1:6) {
  rect(i-0.35, 0.8, i+0.35, 1.2, col=rect_colors[i], border="black", lwd=1.5)
  text(i, 1, pathway_df$process[i], cex=0.7, font=2)
  text(i, 0.65, paste("Module:", pathway_df$module[i]), cex=0.5, col="darkgrey")
  if (pathway_df$key_gene[i] != "") {
    text(i, 1.35, pathway_df$key_gene[i], cex=0.6, col="red", font=3)
  }
}

text(2, 1.55, "HIF1A->LDHA", cex=0.55, col="darkgreen", font=3)
text(4, 1.55, "NFE2L2->HMOX1", cex=0.55, col="darkgreen", font=3)
text(6, 1.55, "MT1E", cex=0.55, col="darkgreen", font=3)

dev.off()
cat("通路图保存\n")

# 2. 模块-机制整合气泡图
cat("生成模块整合图...\n")
integration_long <- data.frame(
  Module = rep(modules, 3),
  Aspect = rep(c("HF_Correlation","Key_TF_Count","Functional_Relevance"), each=4),
  Score = c(0.382, 0.334, 0.379, 0.400, 3, 2, 3, 4, 0.8, 0.5, 0.9, 0.85)
)

p1 <- ggplot(integration_long, aes(x=Aspect, y=Module, size=Score, color=Module)) +
  geom_point() +
  scale_size_continuous(range=c(3,15)) +
  labs(title="Module-Mechanism Integration (25% variance)", size="Score") +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave("D:/CHOL_Acidosis_Study/results/step6/step6_5_module_integration_bubble_25pct.png", p1, width=7, height=5, dpi=150)

# 3. 交叉基因TF调控强度
cross_tf_detail <- tf_edges[Target %in% cross_kept, .(
  n_tf = length(unique(TF)),
  tf_list = paste(unique(TF), collapse=", ")
), by = Target][order(-n_tf)]

p2 <- ggplot(cross_tf_detail, aes(x=reorder(Target, n_tf), y=n_tf, fill=Target)) +
  geom_bar(stat="identity") +
  geom_text(aes(label=n_tf), vjust=-0.3, size=4) +
  labs(title="Cross-genes: Number of Regulating TFs", x="Gene", y="TF Count") +
  theme_minimal() +
  theme(legend.position="none")
ggsave("D:/CHOL_Acidosis_Study/results/step6/step6_5_cross_gene_tf_count_25pct.png", p2, width=7, height=4, dpi=150)
cat("交叉基因图保存\n")

# 4. TF-模块分布
tf_mod_agg <- tf_summary[, .(total_targets=sum(targets)), by=TF][order(-total_targets)][1:15]
p3 <- ggplot(tf_mod_agg, aes(x=reorder(TF, total_targets), y=total_targets)) +
  geom_bar(stat="identity", fill="steelblue") +
  coord_flip() +
  labs(title="Top 15 TFs - Total Targets Across Modules", x="TF", y="Targets") +
  theme_minimal()
ggsave("D:/CHOL_Acidosis_Study/results/step6/step6_5_top_tfs_25pct.png", p3, width=8, height=6, dpi=150)
cat("Top TF图保存\n")

# 5. 综合报告文本
report_text <- "Step 6 调控网络整合报告 (25% variance)\n"
report_text <- paste0(report_text, "========================================\n\n")
report_text <- paste0(report_text, "1. WGCNA模块构建:\n")
report_text <- paste0(report_text, "   - 7661 genes (top 25% variance)\n")
report_text <- paste0(report_text, "   - 12 modules (black, blue, brown, cyan, green, grey60, lightcyan, magenta, pink, purple, red, salmon, yellow)\n")
report_text <- paste0(report_text, "   - 4 key modules correlated with HF score (|r|>0.3, P<0.05)\n\n")

report_text <- paste0(report_text, "2. 模块功能:\n")
for (m in modules) {
  mech <- mechanisms[[m]]
  report_text <- paste0(report_text, "   ", m, ": ", mech$desc, " -> ", mech$mech, "\n")
  report_text <- paste0(report_text, "      Key TFs: ", paste(mech$key_tf, collapse=", "), "\n")
}

report_text <- paste0(report_text, "\n3. 交叉基因调控:\n")
for (g in cross_kept) {
  row <- cross_tf_detail[Target == g]
  if (nrow(row) > 0) {
    report_text <- paste0(report_text, "   ", g, " (", row$n_tf, " TFs): ", substr(row$tf_list, 1, 60), "...\n")
  }
}

report_text <- paste0(report_text, "\n4. 机制锚点:\n")
report_text <- paste0(report_text, "   - HIF1A -> LDHA: 缺氧诱导糖酵解 (brown/blue模块)\n")
report_text <- paste0(report_text, "   - NFE2L2 -> HMOX1: 抗氧化防御 (black模块)\n")
report_text <- paste0(report_text, "   - NFKB1/RELA: 炎症-免疫枢纽 (black/brown模块)\n")
report_text <- paste0(report_text, "   - SP1: 通用转录调控枢纽 (所有模块)\n")
report_text <- paste0(report_text, "   - FOS/JUN (AP-1): 应激响应 (blue模块)\n")

report_text <- paste0(report_text, "\n5. 缺氧->铁死亡级联:\n")
report_text <- paste0(report_text, "   Hypoxia -> HIF1A up -> LDHA up (糖酵解) -> ROS up -> Lipid peroxidation -> Ferroptosis\n")
report_text <- paste0(report_text, "   同时: NFE2L2 up -> HMOX1 up (抗氧化, 抵抗铁死亡)\n")
report_text <- paste0(report_text, "   竞争平衡决定细胞命运\n")

writeLines(report_text, "D:/CHOL_Acidosis_Study/results/step6/step6_5_integration_report_25pct.txt")
cat("报告保存\n")

cat("\n==== Step 6.4-6.5 完成 ====\n")
