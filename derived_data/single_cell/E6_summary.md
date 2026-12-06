# E6 single-cell source and patient-level audit

## Dataset design

- GSE138709: 8 libraries from 5 patients; 4 patients contribute tumor tissue, 3 contribute adjacent tissue, and 2 have paired tumor-adjacent samples. Patient ICC_24 contributes two tumor libraries that are aggregated into one patient profile.
- GSE181878: 3 libraries from 1 patient (tumor, paracancerous tissue, plasma). This is descriptive only and cannot serve as independent patient-level validation.
- GSE201425: 8 selected RNA-seq libraries from 5 patients: 2 iCCA, 1 dCCA and 2 GBC. The resource is immune-cell enriched, so epithelial, fibroblast/CAF-like and endothelial abundance cannot be inferred.

## Label boundaries

- `Epithelial/tumour` is renamed `Epithelial`. Malignancy was not established by CNV inference or pathology linkage.
- `CAF` is renamed `Fibroblast/CAF-like`. Canonical markers do not establish tumor origin or an activated CAF state.
- Cells are not treated as independent replicates. Patient-level means are the analysis unit.

## GSE138709 tumor-only patient comparisons

- Comparisons use the 4 tumor-bearing patients only.
- All ten exact paired tests had four or fewer pairs.
- The smallest attainable unadjusted P value was 0.125; the smallest BH-adjusted value was 0.3125.
- No comparison supports a statistically established between-compartment difference. The tumor-compartment analysis remains descriptive.

## Dataset-specific interpretation

- GSE138709 supports a broad, lineage-level atlas with tumor and adjacent tissue retained separately.
- GSE181878 is one patient and cannot validate cell-type localization at the population level.
- GSE201425 is suitable only for descriptive immune-cell patterns in advanced biliary tract cancer; its epithelial, fibroblast/CAF-like and endothelial labels should not be interpreted as tumor compartments.

## Outputs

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
