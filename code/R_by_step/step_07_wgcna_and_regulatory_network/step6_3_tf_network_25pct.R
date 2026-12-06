# ============================================================================
# Step 6.3: TRRUST TF 调控网络 (25%方差版本)
# 关键模块: black, blue, brown, pink (power=18 重跑后)
# ============================================================================

library(data.table)
library(igraph)

set.seed(42)
cat("==== Step 6.3 TRRUST TF Network (25% variance) ====\n")

# 读取TRRUST
trrust <- fread("D:/CHOL_Acidosis_Study/data/trrust_rawdata.human.tsv")
setnames(trrust, c("TF","Target","Regulation","PMID"))
cat("TRRUST总记录:", nrow(trrust), "\n")

# 读取模块基因
modules <- c("black","blue","brown","pink")
mod_genes <- list()
for (m in modules) {
  df <- fread(paste0("D:/CHOL_Acidosis_Study/results/step6/step6_module_", m, "_genes_25pct.csv"))
  mod_genes[[m]] <- df$gene
}

# 交叉基因
cross_genes <- c("FOS","HMOX1","JUN","LDHA","MT1E")

# 为每个关键模块找调控TF
tf_results <- list()
all_edges <- data.table()

for (m in modules) {
  genes <- mod_genes[[m]]
  cat("\n--- Module", m, "(", length(genes), "genes) ---\n")
  
  # 找TF-靶点对: TF调控模块内基因
  tf_targets <- trrust[Target %in% genes]
  
  if (nrow(tf_targets) > 0) {
    # 统计每个TF调控的模块基因数
    tf_summary <- tf_targets[, .(
      targets = .N,
      targets_list = paste(unique(Target), collapse=";"),
      pmids = paste(unique(PMID), collapse=";"),
      activation = sum(Regulation == "Activation"),
      repression = sum(Regulation == "Repression"),
      unknown = sum(Regulation == "Unknown")
    ), by = TF]
    tf_summary <- tf_summary[order(-targets)]
    tf_summary$module <- m
    tf_results[[m]] <- tf_summary
    
    cat("  调控TF:", nrow(tf_summary), "个\n")
    cat("  Top 5:\n")
    for (i in 1:min(5, nrow(tf_summary))) {
      cat("    ", tf_summary$TF[i], ": ", tf_summary$targets[i], "targets\n")
    }
    
    # 边数据
    edges <- tf_targets[, .(TF, Target, Regulation, PMID)]
    edges$module <- m
    all_edges <- rbindlist(list(all_edges, edges), fill=TRUE)
  } else {
    cat("  No TF targets found\n")
  }
}

# 保存结果
if (nrow(all_edges) > 0) {
  fwrite(all_edges, "D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_edges_25pct.csv")
  
  # 合并TF汇总
  tf_combined <- rbindlist(tf_results, fill=TRUE)
  fwrite(tf_combined, "D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_summary_25pct.csv")
  cat("\nTF边保存: step6_3_tf_edges_25pct.csv\n")
  cat("TF汇总保存: step6_3_tf_summary_25pct.csv\n")
  
  # 特别关注: 调控交叉基因的TF
  cross_tf <- all_edges[Target %in% cross_genes]
  if (nrow(cross_tf) > 0) {
    fwrite(cross_tf, "D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_cross_genes_25pct.csv")
    cat("\n调控交叉基因的TF:\n")
    for (g in cross_genes) {
      tfs <- unique(cross_tf[Target == g, TF])
      cat("  ", g, "->", ifelse(length(tfs)>0, paste(tfs, collapse=", "), "None"), "\n")
    }
  }
  
  # 构建igraph网络并可视化
  cat("\n构建调控网络...\n")
  
  # 选择top TF (按调控靶点数)
  top_tf <- tf_combined[order(-targets)][1:min(20, nrow(tf_combined))]
  
  # 构建子网络: top TF + 它们调控的基因(限制每个TF最多显示10个靶点)
  sub_edges <- all_edges[TF %in% top_tf$TF]
  # 每个TF保留前10个靶点(避免图太乱)
  sub_edges <- sub_edges[, .SD[1:min(10, .N)], by = TF]
  
  nodes <- unique(c(sub_edges$TF, sub_edges$Target))
  node_types <- ifelse(nodes %in% sub_edges$TF, "TF", "Target")
  node_colors <- ifelse(nodes %in% cross_genes, "red",
                 ifelse(node_types == "TF", "gold", "lightblue"))
  
  g <- graph_from_data_frame(sub_edges[, .(TF, Target)], directed=TRUE)
  
  # 保存网络
  write_graph(g, "D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_network_25pct.graphml", format="graphml")
  cat("网络保存: step6_3_tf_network_25pct.graphml\n")
  
  # 可视化
  png("D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_network_25pct.png", width=1200, height=900, res=150)
  set.seed(42)
  layout <- layout_with_fr(g)
  plot(g, layout=layout,
       vertex.color=node_colors[match(V(g)$name, nodes)],
       vertex.size=ifelse(V(g)$name %in% top_tf$TF, 12, 6),
       vertex.label.cex=0.6,
       vertex.label.color="black",
       edge.arrow.size=0.3,
       edge.color="grey60",
       main="TRRUST TF Regulatory Network (25% variance)")
  legend("topright", legend=c("TF","Target","Cross-gene"), 
         col=c("gold","lightblue","red"), pch=19, cex=0.8)
  dev.off()
  cat("网络图保存: step6_3_tf_network_25pct.png\n")
  
  # 模块-specific网络 (每个关键模块单独一张)
  for (m in modules) {
    if (m %in% names(tf_results)) {
      tf_m <- tf_results[[m]]
      top_tf_m <- tf_m[order(-targets)][1:min(15, nrow(tf_m))]
      edges_m <- all_edges[module == m & TF %in% top_tf_m$TF]
      edges_m <- edges_m[, .SD[1:min(8, .N)], by = TF]
      
      if (nrow(edges_m) > 0) {
        g_m <- graph_from_data_frame(edges_m[, .(TF, Target)], directed=TRUE)
        nodes_m <- unique(c(edges_m$TF, edges_m$Target))
        node_colors_m <- ifelse(nodes_m %in% cross_genes, "red",
                          ifelse(nodes_m %in% edges_m$TF, "gold", "lightblue"))
        
        png(paste0("D:/CHOL_Acidosis_Study/results/step6/step6_3_tf_network_", m, "_25pct.png"),
            width=900, height=700, res=150)
        set.seed(42)
        layout_m <- layout_with_fr(g_m)
        plot(g_m, layout=layout_m,
             vertex.color=node_colors_m[match(V(g_m)$name, nodes_m)],
             vertex.size=ifelse(V(g_m)$name %in% top_tf_m$TF, 12, 6),
             vertex.label.cex=0.6,
             vertex.label.color="black",
             edge.arrow.size=0.3,
             edge.color="grey60",
             main=paste("Module", m, "- TF Regulatory Network"))
        dev.off()
      }
    }
  }
  cat("模块-specific网络图完成\n")
}

cat("\n==== Step 6.3 完成 ====\n")
