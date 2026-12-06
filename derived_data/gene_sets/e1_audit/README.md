# E1 gene annotation audit

Date: 2026-11-23

## What was audited

- Original 143-gene ferroptosis core set.
- Final 142-gene scoring set after GABARAP exclusion.
- Membership in the captured FerrDb driver, suppressor, marker and
  unclassified exports.
- The original 14-gene "pro-ferroptotic" and 12-gene "defense" anchor
  panels.
- The direction of FS associations after ACSL3 removal.
- Joint-high versus joint-low anchor-score differences.
- Sensitivity to ESTIMATE stromal and MCP-counter fibroblast composition.

Anchor scores use within-cohort gene-wise z-score means. The non-anchor
sensitivity score is the mean z-score of the remaining detected score genes.
The primary FS remains the original ssGSEA score.

## Findings

- The 142-gene set is a manually curated composite, not a canonical
  ferroptosis-activation signature.
- Only 103 of the 142 genes are represented in the captured FerrDb export;
  the remaining 39 are literature-only unless another source is supplied.
- FerrDb contains 406 symbols with both driver and suppressor records.
  Thirty-four of the final 142 genes have dual driver/suppressor annotations.
- ACSL3 is present in the driver, suppressor and marker exports. Its role is
  context-dependent; the disease-specific functional evidence in
  cholangiocarcinoma is suppressor-like.
- In CCA cells, high ACSL3 expression is associated with RSL3 resistance,
  MUFA-containing phospholipids, and reduced lipid peroxidation. ACSL3
  silencing increases RSL3 sensitivity and lipid peroxidation
  (Sae-Fung et al., *npj Precision Oncology* 2024;
  doi:10.1038/s41698-024-00783-8).
- Removing ACSL3 from the pro-ferroptotic anchor does not remove the problem:
  the revised pro13 and defense12 components remain positively correlated
  with FS and with each other.
- Both the revised pro13 and defense12 scores are higher in joint-high tumors
  in ICGC and E-MTAB-6389. The same direction is seen in TCGA-CHOL but is not
  statistically significant.
- Adjustment for ESTIMATE stromal score or MCP-counter fibroblasts does not
  materially remove these correlations.

## Manuscript decision

The supported description is:

> a mixed, context-dependent ferroptosis-related transcriptional program

The following claims should be removed:

- "established adaptive ferroptosis-resistant phenotype"
- "transcriptional support for a resistant state"
- interpreting FS as evidence of ongoing ferroptotic cell death
- interpreting the defense-score correlation as independent validation

ACSL3 should not be retained as an unqualified pro-ferroptotic gene. It may
be reported separately as a context-dependent, predominantly suppressive
regulator in CCA, with the caveat that this does not establish resistance at
the level of the whole tumor.

## Outputs

- `Supplementary_Table_S2_Ferroptosis_Annotation.xlsx`
- `gene_annotation_audit.csv`
- `gene_set_audit_summary.csv`
- `cohort_gene_coverage.csv`
- `directionality_correlations.csv`
- `joint_high_anchor_scores.csv`
- `E1_summary.md`
- `E1_Chinese_notes.md`

## Verified references

- Sae-Fung A, Vinayavekhin N, Fadeel B, Jitkaew S. ACSL3 is an unfavorable
  prognostic marker in cholangiocarcinoma patients and confers ferroptosis
  resistance in cholangiocarcinoma cells. *npj Precision Oncology*.
  2024;8(1):284. doi:10.1038/s41698-024-00783-8.
- Zhou N, Peng L, Luo Q, et al. FerrDb V3: expanding the manually curated
  resource for regulators and disease associations from ferroptosis to
  regulated cell death. *Nucleic Acids Research*. 2025;54(D1):D572-D582.
  doi:10.1093/nar/gkaf1119.
