# E1：铁死亡基因集与 ACSL3 注释审计

## 结论

1. 当前 142 基因集是人工构建的混合集合，不能称为单向的“铁死亡激活签名”。
2. 142 个基因中，103 个可在本地 FerrDb 导出中检索到；39 个仅来自文献整理，必须在补充材料中逐基因给出处。
3. FerrDb 中有 406 个符号同时具有 driver 和 suppressor 记录，最终 142 基因集中有 34 个属于这种情况，说明方向高度依赖细胞和疾病背景。
4. ACSL3 原来被列入 14 个“促铁死亡”核心基因，是错误的单向注释。胆管癌细胞实验显示：
   - ACSL3 高表达细胞对 RSL3 更抵抗；
   - ACSL3 沉默增加 RSL3 诱导的死亡和脂质过氧化；
   - 机制与 MUFA 掺入磷脂有关。
5. 将 ACSL3 从促铁死亡核心中移除后，FS 与促铁死亡核心、防御核心仍同时正相关；促铁死亡核心与防御核心本身也正相关。因此不能从 FS 推断“铁死亡正在发生”或“整体肿瘤处于抵抗状态”。
6. 联合高分组的促铁死亡核心和防御核心在 ICGC、E-MTAB-6389 中均升高，TCGA 中方向相同但未显著。这进一步说明两套程序同时活跃，不能作单向解释。
7. 校正 ESTIMATE stromal score 或 MCP-counter fibroblast 后，上述相关性基本不变；但转录层面的共变仍不能替代功能实验。

## 正文必须修改

- 把 ACSL3 从“pro-ferroptotic”核心移出。
- 删除“adaptive ferroptosis-resistant phenotype”“support for a resistant state”等表述。
- 将 FS 定义为“mixed, context-dependent ferroptosis-related transcriptional program”。
- 明确区分 ferroptosis-related transcription、ferroptosis susceptibility 和 actual ferroptotic cell death。
- 不再用防御评分相关作为抵抗表型的独立验证。

## 关键文件

- `Supplementary_Table_S2_Ferroptosis_Annotation.xlsx`
- `gene_annotation_audit.csv`
- `gene_set_audit_summary.csv`
- `cohort_gene_coverage.csv`
- `directionality_correlations.csv`
- `joint_high_anchor_scores.csv`
- `E1_summary.md`
- `README.md`

分析脚本：`../e1_gene_annotation_directionality.R`
