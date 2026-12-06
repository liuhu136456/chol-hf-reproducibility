# E4：24 个月切点、生存时间起点与间质校正

## 核心结论

1. **24 个月并非预先设定切点。** 按 12、18、24、30、36 个月的早期区间分别重复分析后，全队列早期联合高分组相对联合低分组的临床校正 HR 分别为 2.94、3.39、3.24、2.82 和 2.61。方向一致，说明 24 个月不是数据中唯一可发现的切点，正文必须写成“事后选择的 2 年临床时间范围”。

2. **24 个月主分析结果。** HS-high/FS-high 对 HS-low/FS-low 的临床校正 HR 为 **3.24（95% CI 1.79–5.87；P<0.001；I²=0%）**，共 143 例、54 个早期死亡。该对比排除 HS/FS 混合组。

3. **间质校正会削弱但不能消除关联。** 在临床变量基础上进一步校正 ESTIMATE stromal score 后，HR 为 **2.77（1.42–5.37；P=0.003）**；进一步校正 MCP-counter fibroblast score 后，HR 为 **2.35（1.21–4.57；P=0.012）**。按 log-HR 计算，分别衰减约 **13.5%** 和 **27.2%**。这说明“间质丰富”是部分解释因素，但不能将关联完全归因于间质比例。

4. **24 个月绝对风险差异。** 三队列合并的 24 个月死亡风险差为 **33.3 个百分点（95% CI 18.1–48.5）**，NNH 约为 **3.0**。由于切点和分组均具有事后性质，该数值只能作为探索性绝对风险描述。

5. **TCGA-CHOL 明显稀疏。** 12 和 18 个月的早期联合高分 HR 不可估计，因为联合低分组早期死亡为 0；24 个月早期仅 5 例死亡（联合高分组 4 例、联合低分组 1 例），HR 为 5.36（0.58–49.68）。因此不能把合并显著性或单个很大的点估计解释为精确的独立验证。

6. **验证队列合并结果主要由 E-MTAB-6389 驱动。** 24 个月验证队列合并 HR 为 4.57（1.63–12.82），但共只有 21 个早期死亡（16 对 5）；E-MTAB-6389 为 12 对 4，TCGA-CHOL 为 4 对 1。由于切点、分组和时间范围都不是预先设定的，不应写成“已独立验证”。

7. **TCGA 分期变量已从原始 AJCC 字段重建。** 原 `stage_simple` 同时存在 “Stage I” 和 “I”，并遗漏 Stage II/III，不适合直接进入 Cox 模型。本次按 **Stage IV vs Stage I–III** 建模，以保持事件数可承受并减少错误分类。

## 生存时间起点

| 队列 | 可用于正文的表述 | 依据 |
|---|---|---|
| E-MTAB-6389 | OS 从 ICC 诊断时起算 | 原文补充方法明确写明 “calculated from the time of ICC diagnosis” |
| TCGA-CHOL | OS 从初次病理诊断时起算 | GDC 的生存字段以索引日期计算；本地下载的全部样本 `days_to_diagnosis=0` |
| ICGC/GSE89749 | 公开资料未明确说明起点 | 临床表含 `Age at surgery` 和 `Overall survival (days)`，但不足以证明 OS 从手术日开始；正文不得继续笼统写“诊断或手术日期” |

## 对正文的直接修改要求

- Methods：把联合高分作为主要暴露，把 HF 加和评分降为次要复合评分；说明 24 个月是事后切点；列出 12–36 个月敏感性分析；说明区间特异性 Cox、完整病例分母和稀疏事件处理。
- Results：主结果使用联合高分 HR，不再以恒定 pooled HF HR 作为最突出的结果；报告间质校正后的衰减，并明确 TCGA 的低事件限制。
- Discussion：把“间质丰富样本的替代指标”列为可部分解释关联的竞争解释；删除把关联直接解释为肿瘤细胞缺氧–铁死亡程序或免疫抑制机制的措辞。
- Limitations：写明 24 个月事后设定、事件数少、EPV<10、TCGA 分层稀疏和 GSE89749 时间起点未明。

## 支持文件

- `E4_comparison_table.csv`
- `E4_summary.md`
- `piecewise_cohort_estimates.csv`
- `piecewise_pooled_estimates.csv`
- `absolute_risk_24m_by_cohort.csv`
- `absolute_risk_24m_pooled.csv`
- `sparse_stratum_flags.csv`
- `analysis_population_flow.csv`
- `time_origin_audit.csv`

分析代码：`../e4_horizon_stromal_sensitivity.R`
