# E1 gene annotation and directionality audit

## Gene-set provenance

- The final score set contains 142 genes; the local FerrDb export contains 103, and 39 are literature-only in this audit.
## Final-set annotation categories

- Context-dependent/dual annotation in FerrDb: 33
- Context-dependent; suppressor-dominant in cholangiocarcinoma: 1
- Driver annotation in FerrDb: 27
- Marker annotation in FerrDb: 1
- Not represented in local FerrDb export; literature curation only: 39
- Suppressor annotation in FerrDb: 34
- Unclassified annotation in FerrDb: 7

- 406 FerrDb symbols have both driver and suppressor records, including 34 
  genes in the final score set. Directional labels are therefore context-dependent.
- The 142-gene set is a manually curated composite, not a canonical unidirectional
  ferroptosis activation signature.

## ACSL3

- ACSL3 was incorrectly included in the original unqualified pro-ferroptotic anchor.
- In cholangiocarcinoma, ACSL3 is associated with RSL3 resistance; ACSL3 silencing
  increases sensitivity to RSL3 (Sae-Fung et al., npj Precision Oncology 2024).
- ACSL3 was removed from the revised pro anchor and is reported separately as a
  context-dependent suppressor.

## Directionality

- Spearman correlations use Fisher-z 95% CIs. BH FDR is calculated
  separately across the three cohorts for each comparison family.
- Anchor components use within-cohort, gene-wise z-score means. The
  non-anchor sensitivity score is the mean z-score of the remaining 115
  to 116 detected score genes; FS itself remains the original ssGSEA score.
- Group contrasts report the rank-biserial effect and a 2,000-resample
  bootstrap 95% CI; BH FDR is calculated across cohorts for each metric.

- Full ssGSEA FS vs original pro14: ICGC rho=0.435 (0.276 to 0.571), P<0.001, FDR<0.001; EMTAB rho=0.667 (0.520 to 0.776), P<0.001, FDR<0.001; TCGA rho=0.246 (-0.095 to 0.536), P=0.153, FDR=0.153.
- Full ssGSEA FS vs revised pro13: ICGC rho=0.431 (0.271 to 0.567), P<0.001, FDR<0.001; EMTAB rho=0.625 (0.466 to 0.746), P<0.001, FDR<0.001; TCGA rho=0.219 (-0.123 to 0.515), P=0.206, FDR=0.206.
- Full ssGSEA FS vs defense12: ICGC rho=0.394 (0.230 to 0.537), P<0.001, FDR<0.001; EMTAB rho=0.587 (0.417 to 0.718), P<0.001, FDR<0.001; TCGA rho=0.481 (0.176 to 0.702), P=0.003, FDR=0.003.
- Full ssGSEA FS vs ACSL3: ICGC rho=0.370 (0.203 to 0.517), P<0.001, FDR<0.001; EMTAB rho=0.315 (0.096 to 0.505), P=0.006, FDR=0.008; TCGA rho=0.325 (-0.009 to 0.594), P=0.057, FDR=0.057.
- Revised pro13 vs defense12: ICGC rho=0.806 (0.732 to 0.861), P<0.001, FDR<0.001; EMTAB rho=0.398 (0.190 to 0.572), P<0.001, FDR<0.001; TCGA rho=0.357 (0.027 to 0.617), P=0.035, FDR=0.035.
- FS without anchor genes vs revised pro13: ICGC rho=0.885 (0.838 to 0.919), P<0.001, FDR<0.001; EMTAB rho=0.535 (0.352 to 0.679), P<0.001, FDR<0.001; TCGA rho=0.653 (0.409 to 0.810), P<0.001, FDR<0.001.
- FS without anchor genes vs defense12: ICGC rho=0.849 (0.789 to 0.893), P<0.001, FDR<0.001; EMTAB rho=0.588 (0.418 to 0.718), P<0.001, FDR<0.001; TCGA rho=0.551 (0.266 to 0.747), P<0.001, FDR<0.001.
- FS without anchor genes vs ACSL3: ICGC rho=0.670 (0.557 to 0.759), P<0.001, FDR<0.001; EMTAB rho=0.395 (0.186 to 0.569), P<0.001, FDR<0.001; TCGA rho=0.774 (0.593 to 0.880), P<0.001, FDR<0.001.
- Full ssGSEA FS vs revised pro13, adjusted for ESTIMATE stromal: ICGC rho=0.428 (0.266 to 0.567), P<0.001, FDR<0.001; EMTAB rho=0.616 (0.450 to 0.741), P<0.001, FDR<0.001; TCGA rho=0.123 (-0.235 to 0.453), P=0.487, FDR=0.487.
- Full ssGSEA FS vs defense12, adjusted for ESTIMATE stromal: ICGC rho=0.392 (0.225 to 0.537), P<0.001, FDR<0.001; EMTAB rho=0.611 (0.443 to 0.737), P<0.001, FDR<0.001; TCGA rho=0.448 (0.118 to 0.689), P=0.008, FDR=0.008.
- Revised pro13 vs defense12, adjusted for ESTIMATE stromal: ICGC rho=0.805 (0.730 to 0.861), P<0.001, FDR<0.001; EMTAB rho=0.410 (0.199 to 0.585), P<0.001, FDR<0.001; TCGA rho=0.316 (-0.036 to 0.599), P=0.068, FDR=0.068.
- Full ssGSEA FS vs revised pro13, adjusted for MCP fibroblast: ICGC rho=0.438 (0.277 to 0.575), P<0.001, FDR<0.001; EMTAB rho=0.625 (0.461 to 0.748), P<0.001, FDR<0.001; TCGA rho=0.107 (-0.251 to 0.439), P=0.547, FDR=0.547.
- Full ssGSEA FS vs defense12, adjusted for MCP fibroblast: ICGC rho=0.397 (0.231 to 0.541), P<0.001, FDR<0.001; EMTAB rho=0.605 (0.436 to 0.733), P<0.001, FDR<0.001; TCGA rho=0.453 (0.124 to 0.693), P=0.007, FDR=0.007.
- Revised pro13 vs defense12, adjusted for MCP fibroblast: ICGC rho=0.805 (0.729 to 0.861), P<0.001, FDR<0.001; EMTAB rho=0.405 (0.193 to 0.581), P<0.001, FDR<0.001; TCGA rho=0.311 (-0.043 to 0.595), P=0.074, FDR=0.074.

## Joint-high versus joint-low anchor scores

- Revised pro13: ICGC n=36 vs 36, rank-biserial=0.330 (95% CI 0.065 to 0.563), P=0.016, FDR=0.024; EMTAB n=25 vs 26, rank-biserial=0.738 (95% CI 0.508 to 0.908), P<0.001, FDR<0.001; TCGA n=12 vs 11, rank-biserial=0.364 (95% CI -0.106 to 0.773), P=0.148, FDR=0.148.
- Defense12: ICGC n=36 vs 36, rank-biserial=0.306 (95% CI 0.043 to 0.545), P=0.026, FDR=0.039; EMTAB n=25 vs 26, rank-biserial=0.689 (95% CI 0.455 to 0.886), P<0.001, FDR<0.001; TCGA n=12 vs 11, rank-biserial=0.455 (95% CI -0.045 to 0.864), P=0.069, FDR=0.069.
- ACSL3: ICGC n=36 vs 36, rank-biserial=0.457 (95% CI 0.224 to 0.676), P<0.001, FDR=0.003; EMTAB n=25 vs 26, rank-biserial=0.483 (95% CI 0.194 to 0.738), P=0.003, FDR=0.005; TCGA n=12 vs 11, rank-biserial=0.136 (95% CI -0.364 to 0.621), P=0.601, FDR=0.601.

## Interpretation guardrails

- Correlation of FS with the pro and defense anchors does not identify ongoing
  ferroptotic cell death or functional resistance.
- The anchors are nested within the original composite score. The non-anchor
  sensitivity reduces, but does not eliminate, this circularity.
- Partial Spearman analyses adjusted for ESTIMATE stromal and MCP-counter
  fibroblast scores test whether the pro/defense co-variation is explained
  by measured tissue composition.
- The defensible description is a mixed, context-dependent ferroptosis-related
  transcriptional program.
- Remove statements that HF-high tumors have an established adaptive,
  ferroptosis-resistant phenotype.

