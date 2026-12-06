# ============================================================================
# Step 6.2: GO/KEGG 富集分析 (25%方差版本)
# 关键模块: black, blue, brown, pink (power=18 重跑后)
# ============================================================================

library(data.table)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

# 增加网络超时
options(timeout=300)

cat("==== Step 6.2 GO/KEGG Enrichment (25% variance) ====\n")

# 读取所有模块基因 + 背景基因集
modules <- c("black","blue","brown","pink")
mod_genes <- list()
all_bg_genes <- c()

for (m in modules) {
  df <- fread(paste0("D:/CHOL_Acidosis_Study/results/step6/step6_module_", m, "_genes_25pct.csv"))
  mod_genes[[m]] <- df$gene
  all_bg_genes <- c(all_bg_genes, df$gene)
  cat("  Module", m, ":", nrow(df), "genes\n")
}

# 去重背景基因
all_bg_genes <- unique(all_bg_genes)
cat("  背景基因总数:", length(all_bg_genes), "\n")

# GO和KEGG结果汇总
go_all <- list()
kegg_all <- list()

for (m in modules) {
  genes <- mod_genes[[m]]
  cat("\n--- Module", m, "(", length(genes), "genes) ---\n")
  
  # GO BP
  cat("  GO BP...\n")
  go <- enrichGO(gene = genes, universe = all_bg_genes,
    OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
    ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.2, readable = TRUE)
  
  if (!is.null(go) && nrow(as.data.frame(go)) > 0) {
    go_df <- as.data.frame(go)
    go_df$module <- m
    go_all[[m]] <- go_df
    cat("    GO terms:", nrow(go_df), "\n")
    cat("    Top:", go_df$Description[1], "(P=", signif(go_df$p.adjust[1], 3), ")\n")
  } else {
    cat("    No significant GO terms\n")
  }
  
  # KEGG (需要ENTREZID)
  cat("  KEGG...\n")
  eg <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  bg_eg <- bitr(all_bg_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  
  if (nrow(eg) > 0 && nrow(bg_eg) > 0) {
    kegg <- enrichKEGG(gene = eg$ENTREZID, universe = bg_eg$ENTREZID,
      organism = 'hsa', pAdjustMethod = "BH", qvalueCutoff = 0.2)
    
    if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
      kegg_df <- as.data.frame(kegg)
      kegg_df$module <- m
      kegg_all[[m]] <- kegg_df
      cat("    KEGG terms:", nrow(kegg_df), "\n")
      cat("    Top:", kegg_df$Description[1], "(P=", signif(kegg_df$p.adjust[1], 3), ")\n")
    } else {
      cat("    No significant KEGG terms\n")
    }
  } else {
    cat("    Gene ID conversion failed\n")
  }
}

# 保存汇总
if (length(go_all) > 0) {
  go_combined <- rbindlist(go_all, fill=TRUE)
  fwrite(go_combined, "D:/CHOL_Acidosis_Study/results/step6/step6_2_go_enrichment_25pct.csv")
  cat("\nGO结果保存: step6_2_go_enrichment_25pct.csv\n")
  
  # 每个模块的气泡图
  for (m in modules) {
    if (m %in% names(go_all)) {
      go_m <- go_all[[m]]
      if (nrow(go_m) >= 5) {
        go_plot <- go_m[1:min(15, nrow(go_m)), ]
        go_plot$y <- factor(go_plot$Description, levels=rev(go_plot$Description))
        
        p <- ggplot(go_plot, aes(x=Count, y=y, size=-log10(p.adjust), color=p.adjust)) +
          geom_point() +
          scale_color_gradient(low="red", high="blue") +
          labs(title=paste("GO BP - Module", m),
               x="Gene Count", y="", size="-log10(adj.P)") +
          theme_minimal()
        ggsave(paste0("D:/CHOL_Acidosis_Study/results/step6/step6_2_go_", m, "_25pct.png"),
               p, width=8, height=6, dpi=150)
      }
    }
  }
}

if (length(kegg_all) > 0) {
  kegg_combined <- rbindlist(kegg_all, fill=TRUE)
  fwrite(kegg_combined, "D:/CHOL_Acidosis_Study/results/step6/step6_2_kegg_enrichment_25pct.csv")
  cat("KEGG结果保存: step6_2_kegg_enrichment_25pct.csv\n")
  
  # 每个模块的KEGG气泡图
  for (m in modules) {
    if (m %in% names(kegg_all)) {
      kegg_m <- kegg_all[[m]]
      if (nrow(kegg_m) >= 3) {
        kegg_plot <- kegg_m[1:min(15, nrow(kegg_m)), ]
        kegg_plot$y <- factor(kegg_plot$Description, levels=rev(kegg_plot$Description))
        
        p <- ggplot(kegg_plot, aes(x=Count, y=y, size=-log10(p.adjust), color=p.adjust)) +
          geom_point() +
          scale_color_gradient(low="red", high="blue") +
          labs(title=paste("KEGG - Module", m),
               x="Gene Count", y="", size="-log10(adj.P)") +
          theme_minimal()
        ggsave(paste0("D:/CHOL_Acidosis_Study/results/step6/step6_2_kegg_", m, "_25pct.png"),
               p, width=8, height=6, dpi=150)
      }
    }
  }
}

# 综合气泡图 (所有模块合并展示Top通路)
cat("\n生成综合富集图...\n")

if (length(go_all) > 0) {
  go_top <- rbindlist(lapply(names(go_all), function(m) {
    df <- go_all[[m]]
    if (nrow(df) > 0) {
      df <- df[1:min(5, nrow(df)), c("Description","p.adjust","Count","module")]
      return(df)
    }
    NULL
  }), fill=TRUE)
  
  if (!is.null(go_top) && nrow(go_top) > 0) {
    go_top$y <- factor(paste(go_top$module, go_top$Description, sep=": "),
      levels=rev(unique(paste(go_top$module, go_top$Description, sep=": "))))
    
    p <- ggplot(go_top, aes(x=Count, y=y, size=-log10(p.adjust), color=module)) +
      geom_point() +
      labs(title="GO BP Enrichment - Key Modules (25% variance)",
           x="Gene Count", y="", size="-log10(adj.P)", color="Module") +
      theme_minimal()
    ggsave("D:/CHOL_Acidosis_Study/results/step6/step6_2_go_combined_25pct.png",
           p, width=10, height=8, dpi=150)
  }
}

cat("\n==== Step 6.2 完成 ====\n")
