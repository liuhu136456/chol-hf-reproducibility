# E6：单细胞患者、组织与文库来源审计

## 关键结论

1. GSE138709 共 8 个文库、5 名患者，但真正有肿瘤组织的是 **4 名患者**。癌旁组织来自 3 名患者，只有 2 名患者同时具有肿瘤和癌旁样本。
2. 患者 ICC_24 有两个肿瘤文库，已合并为 **1 名患者**；患者 ICC_25 只有癌旁组织，不能计入“5 名肿瘤患者”。
3. 肿瘤组织中的患者级比较最多只有 4 对；10 项精确 Wilcoxon 检验的最小 P 值为 0.125，最小 BH FDR 为 0.3125，均不支持显著的区室差异。
4. GSE181878 只有 **1 名患者**的 3 个样本（肿瘤、癌旁、plasma），只能作描述性展示，不能作为独立患者群体验证。
5. GSE201425 选用的 8 个 RNA-seq 文库来自 5 名患者：2 例 iCCA、1 例 dCCA、2 例 GBC。该数据集为免疫细胞富集，不能用于推断上皮、CAF 或内皮区室。

## 标签修正

- `Epithelial/tumour` 改为 `Epithelial`；没有 CNV 或病理配对证据时，不能称为恶性细胞。
- `CAF` 改为 `Fibroblast/CAF-like`；canonical marker 不能确认肿瘤来源或活化 CAF 状态。
- 所有推断以患者为分析单位，不以细胞为独立样本。

## Figure S4 修正

- A：按通路段注释的 UMAP。
- B：5 名患者的组织与文库结构。
- C：仅肿瘤组织的细胞组成。
- D-H：仅使用 4 名有肿瘤组织的患者，展示患者级区室均值。
- ICC_24 的两个肿瘤文库已合并为一名患者。

## 输出

- `Supplementary_Table_S9_Single_Cell_Audit.xlsx`
- `E6_single_cell_library_manifest.csv`
- `GSE138709_umap_celltypes.csv`
- `GSE138709_patient_tissue_compartment_means.csv`
- `GSE138709_tumor_patient_exact_tests.csv`
- `GSE138709_patient_tissue_composition.csv`
- `GSE181878_patient_tissue_compartment_means.csv`
- `GSE201425_patient_tissue_compartment_means.csv`
- `E6_marker_rationale.csv`
- `E6_source_checks.csv`
- `figure_s4/Figure_S4_patient_tissue_resolved.pdf`
- `figure_s4/Figure_S4_patient_tissue_resolved.png`
- `figure_s4/Figure_S4_caption.md`
