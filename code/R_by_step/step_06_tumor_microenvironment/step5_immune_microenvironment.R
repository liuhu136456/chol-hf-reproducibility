# ============================================================================
# Step 5: HF-high vs HF-low 免疫微环境差异分析
# 队列: ICGC (发现) + E-MTAB + TCGA (验证), 仅肿瘤样本
# ============================================================================

library(data.table)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)

set.seed(42)

# ---- 1. 读取表达矩阵和HF分组 ----
cat("==== 读取数据 ====\n")

# IGC
expr_icgc <- fread("D:/CHOL_Acidosis_Study/data/processed/gse89749_gene_expr.csv")
hf_icgc   <- fread("D:/CHOL_Acidosis_Study/results/step3/step3_HF_score_ICGC.csv")

# EMTAB
expr_emtab <- fread("D:/CHOL_Acidosis_Study/data/processed/emtab6389_gene_expr.csv")
# HF score for EMTAB - 需要从step2结果中提取
emtab_scores <- fread("D:/CHOL_Acidosis_Study/results/step2/step2_EMTAB_ssgsea_scores.csv")

# TCGA
expr_tcga <- fread("D:/CHOL_Acidosis_Study/data/processed/tcga_chol_gene_expr.csv")
tcga_scores <- fread("D:/CHOL_Acidosis_Study/results/step2/step2_TCGA_ssgsea_scores.csv")

# ---- 2. 定义基因集 ----

# 5.1.1 MCPcounter-style markers
mcp_markers <- list(
  T_cells             = c("CD3D","CD3E","CD3G","CD247"),
  CD8_T_cells         = c("CD8A","CD8B"),
  Cytotoxic_lymphocytes = c("GZMA","GZMB","PRF1"),
  NK_cells            = c("KLRB1","NCR1","NCR3","KLRC1","KLRD1"),
  B_cells             = c("CD19","CD79A","CD79B","MS4A1"),
  Monocytic_lineage   = c("CD14","CD163","CSF1R"),
  Myeloid_DC          = c("CLEC9A","HLA-DQA1","HLA-DQB1","CD1C"),
  Neutrophils         = c("CSF3R","FPR1","S100A9"),
  Endothelial_cells   = c("PECAM1","VWF","CDH5"),
  Fibroblasts         = c("COL1A1","COL1A2","COL3A1","ACTA2","FAP")
)

# 5.1.2 ESTIMATE-style signatures (key immune/stromal genes)
estimate_immune <- c("IGJ","CD19","CD79A","CD79B","MS4A1","CD3D","CD3E",
  "CD2","CD7","GZMA","GZMB","PRF1","GNLY","CD8A","CD8B","CCL5",
  "CXCL9","CXCL10","CXCL11","CCL2","CCL3","CCL4","CCL8","CCL13",
  "CCL18","CCL19","CCL21","CCR5","CXCR3","CXCL13","IL2","IL12A",
  "IL12B","IL15","FCGR3A","FCGR3B","NKG7","NCR1","NCR3","KLRC1",
  "KLRK1","KLRD1","KLRB1","HCST","TYROBP","CD68","CD163","CD14",
  "CSF1R","LYZ","MARCO","CD86","CD80","HLA-DRA","HLA-DRB1",
  "HLA-DQA1","HLA-DQB1","HLA-DPA1","HLA-DPB1","HLA-A","HLA-B",
  "HLA-C","HLA-E","HLA-F","HLA-G","B2M","TAP1","PSMB9","IRF5",
  "STAT1","IFI30","IFI35","IFI44","IFI44L","IFI6","IFIT1","IFIT2",
  "IFIT3","IFITM1","IFITM2","IFITM3","ISG15","MX1","MX2","OAS1",
  "OAS2","OAS3","OASL","RSAD2","EIF2AK2","HERC5","CMPK2","HELZ2",
  "PARP9","PARP14","RNF213","TNFAIP3","TRIM22","TRIM25","DDX58",
  "IFIH1","TLR3","TLR4","TLR7","TLR8","TLR9","NOD2","NLRP3",
  "PYHIN1","AIM2","CGAS","STING1","IRF3","TBK1","IKBKE","TREX1",
  "RNASEH2A","ADAR","PTPN6","PTPN11","DUSP1","DUSP2","DUSP4",
  "DUSP5","DUSP6","DUSP7","DUSP8","DUSP9","DUSP10","MAPK1",
  "MAPK3","MAPK8","MAPK9","MAPK14","MAPKAPK2","ATF2","ATF4",
  "ATF6","ATF6B","CREB1","CREB3","JUN","FOS","NFKB1","NFKB2",
  "RELA","RELB","REL","IKBKB","IKBKG","CHUK","NEMO","NFKBIA",
  "NFKBIB","TNFAIP3","BCL3","BCL10","CARD11","MALT1","TRAF2",
  "TRAF3","TRAF6","TNFRSF1A","TNFRSF1B","TNFRSF4","TNFRSF9",
  "TNFRSF14","TNFRSF18","CD27","CD40","CD40LG","ICOS","ICOSLG",
  "CD28","CTLA4","PDCD1","CD274","PDCD1LG2","LAG3","HAVCR2",
  "TIGIT","CD226","CD96","ENTPD1","NT5E","IDO1","DOCK2","DOCK8",
  "FYB1","ITK","LCP2","PLCG1","PLCG2","VAV1","VAV2","VAV3",
  "RAC1","RAC2","RHOA","RHOB","CDC42","PAK1","PAK2","PAK3",
  "PAK4","PAK5","PAK6","WAS","WASL","WIPF1","WIPF2","WIPF3",
  "ARPC1A","ARPC1B","ARPC2","ARPC3","ARPC4","ARPC5","ARPC5L")

estimate_stromal <- c("ACTA2","FAP","THY1","PDGFRB","PDGFRA","COL1A1",
  "COL1A2","COL3A1","COL4A1","COL4A2","COL5A1","COL5A2","COL6A1",
  "COL6A2","COL6A3","COL11A1","COL12A1","COL15A1","COL16A1",
  "COL18A1","COL22A1","COL27A1","BGN","DCN","FMOD","LUM",
  "OMD","PRELP","KERA","EPYC","VCAN","NCAN","BCAN","ACAN",
  "TNC","TNMD","SPOCK1","SPOCK2","SPOCK3","THBS1","THBS2",
  "THBS3","THBS4","COMP","CHAD","MATN1","MATN2","MATN3",
  "MATN4","POSTN","CCN1","CCN2","CCN3","CCN4","CCN5","MFAP2",
  "MFAP4","MFAP5","ELN","FBN1","FBN2","FBN3","LTBP1","LTBP2",
  "LTBP3","LTBP4","EMILIN1","EMILIN2","EMILIN3","HAPLN1",
  "HAPLN2","HAPLN3","HAPLN4","Asporin","Aspn","SERPINA3",
  "SERPING1","SERPINF1","SERPINF2","A2M","FN1","VTN","LAMA1",
  "LAMA2","LAMA3","LAMA4","LAMA5","LAMB1","LAMB2","LAMB3",
  "LAMB4","LAMC1","LAMC2","LAMC3","TIMP1","TIMP2","TIMP3",
  "TIMP4","MMP1","MMP2","MMP3","MMP7","MMP8","MMP9","MMP11",
  "MMP12","MMP13","MMP14","MMP16","MMP19","MMP25","ADAM8",
  "ADAM9","ADAM12","ADAM15","ADAM17","ADAM19","ADAM28","ADAM33",
  "ADAMTS1","ADAMTS2","ADAMTS4","ADAMTS5","ADAMTS7","ADAMTS12",
  "ADAMTS13","ADAMTS14","ADAMTS15","ADAMTS16","ADAMTS17",
  "ADAMTS18","ADAMTS19","ADAMTS20","TGFB1","TGFB2","TGFB3",
  "TGFBR1","TGFBR2","TGFBR3","SMAD2","SMAD3","SMAD4","SMAD6",
  "SMAD7","BMP1","BMP2","BMP4","BMP6","BMP7","BMPR1A",
  "BMPR1B","BMPR2","ACVR1","ACVR2A","ACVR2B","ACVRL1",
  "ENG","GDF5","GDF6","GDF7","INHBA","INHBB","INHBC","INHBE",
  "LEFTY1","LEFTY2","NODAL","CFC1","TDGF1","AMH","AMHR2",
  "FST","FSTL1","FSTL3","GREM1","GREM2","NOG","CHRD",
  "CHRDL1","CHRDL2","SMURF1","SMURF2","PMEPA1","SERPINE1",
  "SERPINE2","PLAT","PLAU","SERPINE1","PAI1","SPP1","SPARC",
  "S100A4","S100A6","S100A10","S100A11","S100A13","S100A14",
  "S100A16","VIM","DES","CNN1","TAGLN","MYH11","MYL9",
  "TPM1","TPM2","TPM4","FLNA","FLNB","FLNC","PALLD","LPP",
  "ZYX","SRF","MRTFA","MRTFB","MKL1","MKL2","TEAD1","TEAD2",
  "TEAD3","TEAD4","YAP1","TAZ","WWTR1","CTGF","CYR61",
  "EDN1","EDNRA","EDNRB","ANGPT1","ANGPT2","TEK","TIE1",
  "KDR","FLT1","NRP1","NRP2","PGF","VEGFA","VEGFB","VEGFC",
  "VEGFD","DLL1","DLL4","JAG1","JAG2","NOTCH1","NOTCH2",
  "NOTCH3","NOTCH4","HES1","HEY1","HEY2","HEYL","NID1",
  "NID2","HSPG2","PERLECAN","AGRN","LAMB1","SMPD3","SMPD4",
  "S1PR1","S1PR2","S1PR3","S1PR4","S1PR5","SPTLC1","SPTLC2",
  "CERK","CERS1","CERS2","CERS3","CERS4","CERS5","CERS6",
  "ACER1","ACER2","ACER3","SGMS1","SGMS2","SPHK1","SPHK2",
  "ABCC1","ABCC2","ABCC3","ABCC4","ABCC5","ABCC6","ABCG1",
  "ABCG2","SLC2A1","SLC2A3","SLC16A1","SLC16A3","SLC16A7",
  "CA9","CA12","NT5E","CD39","ENTPD1","CD73","ENPP1","ENPP2",
  "ENPP3","CD38","BST1","NAMPT","NNMT","IDO1","TDO2","KYNU",
  "KMO","KYNu","AFMID","KYAT1","KYAT3","CCBL1","CCBL2",
  "AADAT","CAT","GPX1","GPX2","GPX3","GPX4","SOD1","SOD2",
  "SOD3","CAT","PRDX1","PRDX2","PRDX3","PRDX4","PRDX5",
  "PRDX6","TXN","TXNRD1","TXNRD2","TXNRD3","GSR","GSS",
  "MGST1","MGST2","MGST3","PTGS1","PTGS2","ALOX5","ALOX5AP",
  "ALOX12","ALOX12B","ALOX15","ALOX15B","ALOXE3","CYP1A1",
  "CYP1A2","CYP1B1","CYP2E1","CYP3A4","CYP3A5","EPHX1",
  "EPHX2","GSTP1","GSTM1","GSTA1","GSTA2","GSTA3","GSTA4",
  "GSTA5","GSTT1","GSTT2","GSTO1","GSTO2","GSTZ1","MGST1",
  "MGST2","MGST3","ABCC1","ABCC2","ABCC3","ABCC4","ABCC5",
  "ABCC6","ABCG1","ABCG2","NQO1","NQO2","HMOX1","HMOX2",
  "BLVR","BLVRA","BLVRB","FECH","FTH1","FTL","SLC11A2",
  "SLC40A1","TFRC","CP","HEPH","LCN2","LTF","HP","HPR",
  "HPX","TF","TFR2","HAMP","HEPCIDIN","SLC39A1","SLC39A2",
  "SLC39A3","SLC39A4","SLC39A5","SLC39A6","SLC39A7","SLC39A8",
  "SLC39A9","SLC39A10","SLC39A11","SLC39A12","SLC39A13","SLC39A14",
  "ZIP1","ZIP2","ZIP3","ZIP4","ZIP5","ZIP6","ZIP7","ZIP8",
  "ZIP9","ZIP10","ZIP11","ZIP12","ZIP13","ZIP14","MT1A",
  "MT1B","MT1E","MT1F","MT1G","MT1H","MT1M","MT1X","MT2A",
  "MT3","MT4","SOD1","SOD2","SOD3","GPX1","GPX2","GPX3",
  "GPX4","PRDX1","PRDX2","PRDX3","PRDX4","PRDX5","PRDX6",
  "TXN","TXNRD1","TXNRD2","GSR","GSS","CAT","HMOX1",
  "HMOX2","NQO1","NQO2","GCLC","GCLM","GGT1","GGT5",
  "CHAC1","CHAC2","SLC7A11","SLC3A2","GPX4","ACSL4",
  "LPCAT3","ALOX15","ALOX15B","PTGS2","NOX1","NOX2",
  "NOX3","NOX4","NOX5","DUOX1","DUOX2","CYBB","CYBA",
  "NCF1","NCF2","NCF4","RAC1","RAC2","PLD1","PLD2",
  "PLD3","PLD4","DGKQ","DGKH","DGKA","DGKB","DGKD",
  "DGKE","DGKG","DGKI","DGKZ","DGKZ","DGKQ","PLA2G4A",
  "PLA2G4B","PLA2G4C","PLA2G4D","PLA2G4E","PLA2G4F",
  "PLA2G2A","PLA2G2D","PLA2G2E","PLA2G2F","PLA2G5",
  "PLA2G6","PLA2G7","PLA2G10","PLA2G12A","PLA2G12B",
  "PLA2G15","PLA2G16","PLA2G1B","PLA2G3","PLA2G7",
  "iPLA2","cPLA2","sPLA2","ACSBG1","ACSBG2","ACSL1",
  "ACSL3","ACSL4","ACSL5","ACSL6","ACSVL3","ACSVL4",
  "ACSVL5","ACSVL6","ELOVL1","ELOVL2","ELOVL3","ELOVL4",
  "ELOVL5","ELOVL6","ELOVL7","SCD","SCD5","FADS1",
  "FADS2","FADS3","FADS6","ELOVL1","ELOVL2","ELOVL3",
  "ELOVL4","ELOVL5","ELOVL6","ELOVL7","LPCAT1","LPCAT2",
  "LPCAT3","LPCAT4","AGPAT1","AGPAT2","AGPAT3","AGPAT4",
  "AGPAT5","GPAT1","GPAT2","GPAT3","GPAT4","LCLAT1",
  "LCLAT2","MBOAT1","MBOAT2","MBOAT4","MBOAT7","CPT1A",
  "CPT1B","CPT1C","CPT2","CACT","ACADVL","ACADM","ACADS",
  "ACADSB","ACAD11","ACAD10","ACAD9","ACAD8","ACAD7",
  "ACAD6","ACAD5","ACAD4","ACAD3","ACAD2","ACAD1",
  "ECHS1","ECH1","ECI1","ECI2","HADHA","HADHB","HADH",
  "ACAA1","ACAA2","ACAT1","ACAT2","HMGCS1","HMGCS2",
  "HMGCL","HMGCLL1","BDH1","BDH2","OXCT1","OXCT2",
  "ACSS1","ACSS2","ACSS3","ACACA","ACACB","FASN",
  "SCD","SCD5","ELOVL1","ELOVL2","ELOVL3","ELOVL4",
  "ELOVL5","ELOVL6","ELOVL7","FADS1","FADS2","FADS3",
  "FADS6","LPCAT1","LPCAT2","LPCAT3","LPCAT4","AGPAT1",
  "AGPAT2","AGPAT3","AGPAT4","AGPAT5","GPAT1","GPAT2",
  "GPAT3","GPAT4","MBOAT1","MBOAT2","MBOAT4","MBOAT7",
  "DGAT1","DGAT2","PNPLA2","PNPLA3","LIPE","MGLL",
  "HSL","ATGL","CES1","CES2","CES3","CES4","CES5",
  "PPT1","PPT2","ASAH1","ASAH2","ACER1","ACER2","ACER3",
  "SMPD1","SMPD2","SMPD3","SMPD4","CERK","CERS1",
  "CERS2","CERS3","CERS4","CERS5","CERS6","SPHK1",
  "SPHK2","S1PR1","S1PR2","S1PR3","S1PR4","S1PR5")

# 5.2 免疫逃逸评分基因集
immune_escape <- list(
  CYT = c("GZMA","PRF1"),  # Cytolytic activity
  TIDE_dysfunction = c("IFNG","PDCD1","CD274","CTLA4","HAVCR2","LAG3","TIGIT"),
  TIDE_exclusion = c("COL1A1","COL1A2","COL3A1","ACTA2","FAP","THY1","PDGFRB")
)

# 5.3 检查点分子
checkpoint_genes <- c("CD274","PDCD1","CTLA4","LAG3","TIGIT","HAVCR2","IDO1","ENTPD1","NT5E")

# 5.4 CAF/间质基因集
caf_markers <- c("ACTA2","FAP","COL1A1","COL1A2","COL3A1","COL6A3","THY1","PDGFRB","PDGFRA","S100A4","VIM","DES","TAGLN")
tme_markers <- c("ACTA2","FAP","COL1A1","COL1A2","COL3A1","THY1","S100A4","VIM","CDH11","POSTN","CCN2","MMP2","MMP9","TIMP1")

# ---- 3. 帮助函数 ----

# 计算signature评分：取可用基因，标准化后均值
calc_signature_score <- function(expr_mat, genes, id_col="gene") {
  available <- genes[genes %in% expr_mat[[id_col]]]
  if (length(available) == 0) {
    cat("WARNING: No genes available for signature\n")
    return(NULL)
  }
  if (length(available) < length(genes) * 0.5) {
    cat("WARNING: Only", length(available), "/", length(genes), "genes available\n")
  }
  gene_expr <- expr_mat[eval(parse(text=id_col)) %in% available]
  gene_mat <- as.matrix(gene_expr[, -id_col, with=FALSE])
  rownames(gene_mat) <- gene_expr[[id_col]]
  
  # Z-score per gene across samples, then mean
  z_mat <- t(scale(t(gene_mat)))
  z_mat[is.na(z_mat)] <- 0  # constant genes -> 0
  scores <- colMeans(z_mat)
  return(scores)
}

# 从expr matrix (gene x sample) 提取特定样本
calc_signature_score_mat <- function(expr_mat, genes) {
  available <- genes[genes %in% rownames(expr_mat)]
  if (length(available) == 0) return(NULL)
  gene_sub <- expr_mat[available, , drop=FALSE]
  z_mat <- t(scale(t(gene_sub)))
  z_mat[is.na(z_mat)] <- 0
  colMeans(z_mat)
}

# ---- 4. 处理ICGC数据 ----
cat("\n==== 处理ICGC ====\n")
# ICGC: expr matrix gene x sample
expr_icgc_mat <- as.matrix(expr_icgc[, -1, with=FALSE])
rownames(expr_icgc_mat) <- expr_icgc$gene
samples_icgc <- colnames(expr_icgc_mat)

# 确定ICGC肿瘤样本（从hf_icgc中，所有都是肿瘤）
icgc_tumor_samples <- hf_icgc$sample_id[hf_icgc$sample_id %in% samples_icgc]
expr_icgc_tumor <- expr_icgc_mat[, icgc_tumor_samples, drop=FALSE]

# HF分组
hf_icgc_sub <- hf_icgc[sample_id %in% icgc_tumor_samples]
hf_groups_icgc <- setNames(hf_icgc_sub$HF_group, hf_icgc_sub$sample_id)
hf_scores_icgc <- setNames(hf_icgc_sub$HF, hf_icgc_sub$sample_id)

# 5.1 MCPcounter scores for ICGC
cat("  MCPcounter...\n")
mcp_icgc <- data.table(sample_id = icgc_tumor_samples)
for (cell_type in names(mcp_markers)) {
  scores <- calc_signature_score_mat(expr_icgc_tumor, mcp_markers[[cell_type]])
  if (!is.null(scores)) {
    mcp_icgc[[cell_type]] <- scores[match(icgc_tumor_samples, names(scores))]
  }
}

# 5.1 ESTIMATE scores for ICGC
cat("  ESTIMATE...\n")
est_immune_icgc <- calc_signature_score_mat(expr_icgc_tumor, estimate_immune)
est_stromal_icgc <- calc_signature_score_mat(expr_icgc_tumor, estimate_stromal)

# 5.2 免疫逃逸评分 for ICGC
cat("  Immune escape...\n")
cyt_icgc <- calc_signature_score_mat(expr_icgc_tumor, immune_escape$CYT)
tide_dys_icgc <- calc_signature_score_mat(expr_icgc_tumor, immune_escape$TIDE_dysfunction)
tide_exc_icgc <- calc_signature_score_mat(expr_icgc_tumor, immune_escape$TIDE_exclusion)

# 5.3 检查点分子 for ICGC
cat("  Checkpoints...\n")
check_icgc <- data.table(sample_id = icgc_tumor_samples)
for (gene in checkpoint_genes) {
  if (gene %in% rownames(expr_icgc_tumor)) {
    check_icgc[[gene]] <- as.vector(expr_icgc_tumor[gene, icgc_tumor_samples])
  }
}

# 5.4 CAF/间质 for ICGC
cat("  CAF...\n")
caf_icgc <- calc_signature_score_mat(expr_icgc_tumor, caf_markers)
tme_icgc <- calc_signature_score_mat(expr_icgc_tumor, tme_markers)

# ---- 5. 处理EMTAB数据 ----
cat("\n==== 处理E-MTAB ====\n")
# EMTAB: expr matrix gene_symbol x sample (first row seems to be --- placeholder)
expr_emtab_mat <- as.matrix(expr_emtab[2:nrow(expr_emtab), -1, with=FALSE])
rownames(expr_emtab_mat) <- expr_emtab$gene_symbol[2:nrow(expr_emtab)]
expr_emtab_mat <- apply(expr_emtab_mat, 2, as.numeric)
rownames(expr_emtab_mat) <- expr_emtab$gene_symbol[2:nrow(expr_emtab)]

# 肿瘤样本 (ICCxxxG)
emtab_samples <- colnames(expr_emtab_mat)
emtab_tumor_samples <- emtab_samples[grep("G$", emtab_samples)]
expr_emtab_tumor <- expr_emtab_mat[, emtab_tumor_samples, drop=FALSE]

# HF score for EMTAB tumor samples
emtab_scores_sub <- emtab_scores[sample %in% emtab_tumor_samples]
emtab_scores_sub[, z_HS := scale(hypoxia_score)[,1]]
emtab_scores_sub[, z_FS := scale(ferroptosis_score)[,1]]
emtab_scores_sub[, HF := z_HS + z_FS]
hf_scores_emtab <- setNames(emtab_scores_sub$HF, emtab_scores_sub$sample)

# 三分位分组
hf_q_emtab <- quantile(hf_scores_emtab, c(1/3, 2/3), na.rm=TRUE)
hf_groups_emtab <- cut(hf_scores_emtab,
  breaks=c(-Inf, hf_q_emtab[1], hf_q_emtab[2], Inf),
  labels=c("HF-low","HF-mid","HF-high"))

# 5.1 MCPcounter for EMTAB
cat("  MCPcounter...\n")
mcp_emtab <- data.table(sample_id = emtab_tumor_samples)
for (cell_type in names(mcp_markers)) {
  scores <- calc_signature_score_mat(expr_emtab_tumor, mcp_markers[[cell_type]])
  if (!is.null(scores)) {
    mcp_emtab[[cell_type]] <- scores[match(emtab_tumor_samples, names(scores))]
  }
}

# 5.1 ESTIMATE for EMTAB
cat("  ESTIMATE...\n")
est_immune_emtab <- calc_signature_score_mat(expr_emtab_tumor, estimate_immune)
est_stromal_emtab <- calc_signature_score_mat(expr_emtab_tumor, estimate_stromal)

# 5.2 免疫逃逸 for EMTAB
cat("  Immune escape...\n")
cyt_emtab <- calc_signature_score_mat(expr_emtab_tumor, immune_escape$CYT)
tide_dys_emtab <- calc_signature_score_mat(expr_emtab_tumor, immune_escape$TIDE_dysfunction)
tide_exc_emtab <- calc_signature_score_mat(expr_emtab_tumor, immune_escape$TIDE_exclusion)

# 5.3 检查点 for EMTAB
cat("  Checkpoints...\n")
check_emtab <- data.table(sample_id = emtab_tumor_samples)
for (gene in checkpoint_genes) {
  if (gene %in% rownames(expr_emtab_tumor)) {
    check_emtab[[gene]] <- as.vector(expr_emtab_tumor[gene, emtab_tumor_samples])
  }
}

# 5.4 CAF/间质 for EMTAB
cat("  CAF...\n")
caf_emtab <- calc_signature_score_mat(expr_emtab_tumor, caf_markers)
tme_emtab <- calc_signature_score_mat(expr_emtab_tumor, tme_markers)

# ---- 6. 处理TCGA数据 ----
cat("\n==== 处理TCGA ====\n")
# TCGA: expr matrix gene x sample
expr_tcga_mat <- as.matrix(expr_tcga[, -1, with=FALSE])
rownames(expr_tcga_mat) <- expr_tcga$gene
samples_tcga <- colnames(expr_tcga_mat)

# TCGA肿瘤样本 (01A = tumor, 11A = normal)
tcga_tumor_samples <- samples_tcga[grep("-01A-", samples_tcga)]
expr_tcga_tumor <- expr_tcga_mat[, tcga_tumor_samples, drop=FALSE]

# HF score for TCGA tumor
tcga_scores_sub <- tcga_scores[sample %in% tcga_tumor_samples]
tcga_scores_sub[, z_HS := scale(hypoxia_score)[,1]]
tcga_scores_sub[, z_FS := scale(ferroptosis_score)[,1]]
tcga_scores_sub[, HF := z_HS + z_FS]
hf_scores_tcga <- setNames(tcga_scores_sub$HF, tcga_scores_sub$sample)

# 三分位分组
hf_q_tcga <- quantile(hf_scores_tcga, c(1/3, 2/3), na.rm=TRUE)
hf_groups_tcga <- cut(hf_scores_tcga,
  breaks=c(-Inf, hf_q_tcga[1], hf_q_tcga[2], Inf),
  labels=c("HF-low","HF-mid","HF-high"))

# 5.1 MCPcounter for TCGA
cat("  MCPcounter...\n")
mcp_tcga <- data.table(sample_id = tcga_tumor_samples)
for (cell_type in names(mcp_markers)) {
  scores <- calc_signature_score_mat(expr_tcga_tumor, mcp_markers[[cell_type]])
  if (!is.null(scores)) {
    mcp_tcga[[cell_type]] <- scores[match(tcga_tumor_samples, names(scores))]
  }
}

# 5.1 ESTIMATE for TCGA
cat("  ESTIMATE...\n")
est_immune_tcga <- calc_signature_score_mat(expr_tcga_tumor, estimate_immune)
est_stromal_tcga <- calc_signature_score_mat(expr_tcga_tumor, estimate_stromal)

# 5.2 免疫逃逸 for TCGA
cat("  Immune escape...\n")
cyt_tcga <- calc_signature_score_mat(expr_tcga_tumor, immune_escape$CYT)
tide_dys_tcga <- calc_signature_score_mat(expr_tcga_tumor, immune_escape$TIDE_dysfunction)
tide_exc_tcga <- calc_signature_score_mat(expr_tcga_tumor, immune_escape$TIDE_exclusion)

# 5.3 检查点 for TCGA
cat("  Checkpoints...\n")
check_tcga <- data.table(sample_id = tcga_tumor_samples)
for (gene in checkpoint_genes) {
  if (gene %in% rownames(expr_tcga_tumor)) {
    check_tcga[[gene]] <- as.vector(expr_tcga_tumor[gene, tcga_tumor_samples])
  }
}

# 5.4 CAF/间质 for TCGA
cat("  CAF...\n")
caf_tcga <- calc_signature_score_mat(expr_tcga_tumor, caf_markers)
tme_tcga <- calc_signature_score_mat(expr_tcga_tumor, tme_markers)

# ---- 7. 整合所有免疫指标 ----
cat("\n==== 整合免疫指标 ====\n")

# ICGC
immune_icgc <- data.table(
  sample_id = icgc_tumor_samples,
  cohort = "ICGC",
  HF_group = as.character(hf_groups_icgc[icgc_tumor_samples]),
  HF_score = as.numeric(hf_scores_icgc[icgc_tumor_samples]),
  ESTIMATE_Immune = est_immune_icgc[icgc_tumor_samples],
  ESTIMATE_Stromal = est_stromal_icgc[icgc_tumor_samples],
  CYT_score = cyt_icgc[icgc_tumor_samples],
  TIDE_dysfunction = tide_dys_icgc[icgc_tumor_samples],
  TIDE_exclusion = tide_exc_icgc[icgc_tumor_samples],
  CAF_score = caf_icgc[icgc_tumor_samples],
  TME_score = tme_icgc[icgc_tumor_samples]
)
# Merge MCPcounter
immune_icgc <- merge(immune_icgc, mcp_icgc, by="sample_id", all.x=TRUE)
# Merge checkpoints
immune_icgc <- merge(immune_icgc, check_icgc, by="sample_id", all.x=TRUE)

# EMTAB
immune_emtab <- data.table(
  sample_id = emtab_tumor_samples,
  cohort = "EMTAB",
  HF_group = as.character(hf_groups_emtab),
  HF_score = as.numeric(hf_scores_emtab[emtab_tumor_samples]),
  ESTIMATE_Immune = est_immune_emtab[emtab_tumor_samples],
  ESTIMATE_Stromal = est_stromal_emtab[emtab_tumor_samples],
  CYT_score = cyt_emtab[emtab_tumor_samples],
  TIDE_dysfunction = tide_dys_emtab[emtab_tumor_samples],
  TIDE_exclusion = tide_exc_emtab[emtab_tumor_samples],
  CAF_score = caf_emtab[emtab_tumor_samples],
  TME_score = tme_emtab[emtab_tumor_samples]
)
immune_emtab <- merge(immune_emtab, mcp_emtab, by="sample_id", all.x=TRUE)
immune_emtab <- merge(immune_emtab, check_emtab, by="sample_id", all.x=TRUE)

# TCGA
immune_tcga <- data.table(
  sample_id = tcga_tumor_samples,
  cohort = "TCGA",
  HF_group = as.character(hf_groups_tcga),
  HF_score = as.numeric(hf_scores_tcga[tcga_tumor_samples]),
  ESTIMATE_Immune = est_immune_tcga[tcga_tumor_samples],
  ESTIMATE_Stromal = est_stromal_tcga[tcga_tumor_samples],
  CYT_score = cyt_tcga[tcga_tumor_samples],
  TIDE_dysfunction = tide_dys_tcga[tcga_tumor_samples],
  TIDE_exclusion = tide_exc_tcga[tcga_tumor_samples],
  CAF_score = caf_tcga[tcga_tumor_samples],
  TME_score = tme_tcga[tcga_tumor_samples]
)
immune_tcga <- merge(immune_tcga, mcp_tcga, by="sample_id", all.x=TRUE)
immune_tcga <- merge(immune_tcga, check_tcga, by="sample_id", all.x=TRUE)

# Combine all cohorts
immune_all <- rbind(immune_icgc, immune_emtab, immune_tcga, fill=TRUE)
fwrite(immune_all, "D:/CHOL_Acidosis_Study/results/step5/step5_immune_scores_all_cohorts.csv")
cat("Saved: step5_immune_scores_all_cohorts.csv (", nrow(immune_all), "samples)\n")

# ---- 8. 5.5 统计汇总: Wilcoxon + 一致性 ----
cat("\n==== 5.5 统计汇总 ====\n")

# 选择要分析的免疫指标（排除sample_id, cohort, HF_group, HF_score）
metric_cols <- setdiff(names(immune_all), c("sample_id","cohort","HF_group","HF_score"))

cohorts <- c("ICGC","EMTAB","TCGA")
results_list <- list()

for (metric in metric_cols) {
  for (coh in cohorts) {
    sub <- immune_all[cohort == coh & HF_group %in% c("HF-high","HF-low")]
    if (nrow(sub) < 5) next
    
    high_vals <- sub[HF_group == "HF-high"][[metric]]
    low_vals  <- sub[HF_group == "HF-low"][[metric]]
    
    high_vals <- high_vals[!is.na(high_vals)]
    low_vals <- low_vals[!is.na(low_vals)]
    
    if (length(high_vals) < 3 | length(low_vals) < 3) next
    
    # Wilcoxon rank-sum
    wt <- wilcox.test(high_vals, low_vals, exact=FALSE)
    
    # Direction
    direction <- ifelse(median(high_vals, na.rm=TRUE) > median(low_vals, na.rm=TRUE), "Up", "Down")
    
    # Effect size (rank-biserial correlation)
    rbc <- as.numeric(wt$statistic) / (length(high_vals) * length(low_vals))
    
    results_list[[length(results_list)+1]] <- data.table(
      Cohort = coh,
      Metric = metric,
      HF_high_median = median(high_vals, na.rm=TRUE),
      HF_low_median = median(low_vals, na.rm=TRUE),
      Direction = direction,
      W_statistic = as.numeric(wt$statistic),
      P_value = wt$p.value,
      Effect_size = rbc,
      N_high = length(high_vals),
      N_low = length(low_vals)
    )
  }
}

results_dt <- rbindlist(results_list, fill=TRUE)

# BH-FDR per cohort
results_dt[, FDR := p.adjust(P_value, method="BH"), by=Cohort]

# Cross-cohort consistency
consistency <- results_dt[, .(
  N_cohorts = .N,
  N_up = sum(Direction == "Up"),
  N_down = sum(Direction == "Down"),
  Consistent = (sum(Direction == "Up") == .N | sum(Direction == "Down") == .N),
  N_sig_FDR = sum(FDR < 0.05, na.rm=TRUE),
  P_values = paste(signif(P_value, 3), collapse="; "),
  FDR_values = paste(signif(FDR, 3), collapse="; ")
), by=Metric]

consistency[, Consensus := ifelse(Consistent, 
  ifelse(N_up > N_down, "Up (consistent)", "Down (consistent)"), 
  "Inconsistent")]

fwrite(results_dt, "D:/CHOL_Acidosis_Study/results/step5/step5_wilcoxon_results_per_cohort.csv")
fwrite(consistency, "D:/CHOL_Acidosis_Study/results/step5/step5_cross_cohort_consistency.csv")
cat("Saved: step5_wilcoxon_results_per_cohort.csv\n")
cat("Saved: step5_cross_cohort_consistency.csv\n")

# ---- 9. 可视化 ----
cat("\n==== 生成图表 ====\n")

# 9.1 热图: 免疫指标 x 队列 x HF组
heatmap_data <- immune_all[HF_group %in% c("HF-high","HF-low"), 
  lapply(.SD, function(x) median(x, na.rm=TRUE)), 
  by=.(cohort, HF_group), 
  .SDcols = metric_cols]

# Melt for plotting
hm_melt <- melt(heatmap_data, id.vars=c("cohort","HF_group"), 
  variable.name="Metric", value.name="Median_Score")
hm_melt[, Group := paste(cohort, HF_group, sep="_")]

# Select top consistent metrics for heatmap
top_metrics <- consistency[Consistent == TRUE & N_sig_FDR >= 1, Metric]
if (length(top_metrics) < 5) {
  top_metrics <- consistency[order(-N_sig_FDR)][1:min(15, nrow(consistency)), Metric]
}

hm_plot <- hm_melt[Metric %in% top_metrics]
hm_plot[, Metric := factor(Metric, levels=rev(top_metrics))]

p_heat <- ggplot(hm_plot, aes(x=Group, y=Metric, fill=Median_Score)) +
  geom_tile(color="white", linewidth=0.5) +
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0,
    name="Median Z-score") +
  theme_minimal() +
  labs(title="Immune Microenvironment: HF-high vs HF-low",
    subtitle="Median signature scores across cohorts", x="", y="") +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave("D:/CHOL_Acidosis_Study/results/step5/step5_heatmap_immune_metrics.png",
  p_heat, width=10, height=12, dpi=300)
ggsave("D:/CHOL_Acidosis_Study/results/step5/step5_heatmap_immune_metrics.pdf",
  p_heat, width=10, height=12)
cat("  Saved heatmap\n")

# 9.2 箱线图: 关键免疫指标
key_metrics <- c("ESTIMATE_Immune","CYT_score","CAF_score","TIDE_exclusion",
  "T_cells","CD8_T_cells","NK_cells","B_cells","Monocytic_lineage",
  "CD274","PDCD1","CTLA4")
key_metrics <- key_metrics[key_metrics %in% metric_cols]

for (metric in key_metrics) {
  plot_data <- immune_all[HF_group %in% c("HF-high","HF-low") & !is.na(get(metric))]
  if (nrow(plot_data) < 10) next
  
  p <- ggplot(plot_data, aes_string(x="HF_group", y=metric, fill="HF_group")) +
    geom_boxplot(alpha=0.7, outlier.size=0.5) +
    geom_jitter(width=0.2, alpha=0.3, size=0.5) +
    facet_wrap(~cohort, scales="free_y") +
    scale_fill_manual(values=c("HF-high"="#E74C3C","HF-low"="#3498DB")) +
    labs(title=paste(metric, "by HF group"), x="", y="Score") +
    theme_bw() +
    theme(legend.position="none")
  
  # Add p-values
  tryCatch({
    p <- p + stat_compare_means(method="wilcox.test", 
      comparisons=list(c("HF-low","HF-high")),
      label="p.signif", tip.length=0.01)
  }, error=function(e) NULL)
  
  safe_name <- gsub("/","_", metric)
  ggsave(paste0("D:/CHOL_Acidosis_Study/results/step5/step5_boxplot_", safe_name, ".png"),
    p, width=10, height=6, dpi=300)
}
cat("  Saved boxplots for", length(key_metrics), "metrics\n")

# 9.3 相关矩阵: HF score vs 免疫指标
cat("  Correlation matrix...\n")
cor_results <- list()
for (coh in cohorts) {
  sub <- immune_all[cohort == coh]
  cor_vec <- sapply(metric_cols, function(m) {
    x <- sub[[m]]
    y <- sub$HF_score
    idx <- complete.cases(x, y)
    if (sum(idx) < 5) return(NA)
    cor(x[idx], y[idx], method="spearman", use="complete.obs")
  })
  cor_results[[coh]] <- cor_vec
}

cor_mat <- do.call(cbind, cor_results)
cor_dt <- data.table(Metric = metric_cols, cor_mat)
fwrite(cor_dt, "D:/CHOL_Acidosis_Study/results/step5/step5_HF_correlation_matrix.csv")

# Plot correlation heatmap
cor_melt <- melt(cor_dt, id.vars="Metric", variable.name="Cohort", value.name="Spearman_rho")
cor_melt <- cor_melt[!is.na(Spearman_rho)]

p_cor <- ggplot(cor_melt, aes(x=Cohort, y=Metric, fill=Spearman_rho)) +
  geom_tile(color="white") +
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0,
    limits=c(-1,1), name="Spearman rho") +
  geom_text(aes(label=round(Spearman_rho, 2)), size=3) +
  theme_minimal() +
  labs(title="HF Score vs Immune Microenvironment Correlation",
    subtitle="Spearman correlation across cohorts", x="", y="") +
  theme(axis.text.y=element_text(size=8))

ggsave("D:/CHOL_Acidosis_Study/results/step5/step5_correlation_heatmap_HF_immune.png",
  p_cor, width=8, height=14, dpi=300)
ggsave("D:/CHOL_Acidosis_Study/results/step5/step5_correlation_heatmap_HF_immune.pdf",
  p_cor, width=8, height=14)
cat("  Saved correlation heatmap\n")

# 9.4 森林图: 跨队列一致的免疫差异
# (仅保存数据，森林图可手动绘制)
cat("  Forest plot...\n")
# 生成分组中位数差异数据

forest_summary <- results_dt[Metric %in% top_metrics, .(
  Median_diff = median(HF_high_median - HF_low_median, na.rm=TRUE),
  N_sig = sum(FDR < 0.05, na.rm=TRUE),
  P_combined = paste(signif(P_value, 2), collapse="; ")
), by=.(Metric, Cohort)]

# Actually let's just save a simpler summary
fwrite(forest_summary, "D:/CHOL_Acidosis_Study/results/step5/step5_forest_data.csv")

# ---- 10. 最终汇总报告 ----
cat("\n==== Step 5 完成 ====\n")
cat("样本数:", nrow(immune_all), "\n")
cat("队列:", paste(unique(immune_all$cohort), collapse=", "), "\n")
cat("一致且显著的指标 (≥2队列FDR<0.05):\n")
print(consistency[N_sig_FDR >= 2 & Consistent == TRUE, .(Metric, Consensus, N_sig_FDR)])
cat("\n所有文件已保存到 results/step5/\n")
