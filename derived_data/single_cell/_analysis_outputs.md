# Analysis Outputs

Generated: 2026-12-02
Study type: single-cell source audit and patient-level aggregation

## Tables
- `Supplementary_Table_S9_Single_Cell_Audit.xlsx` - reviewer-ready workbook
- `E6_single_cell_library_manifest.csv` - exact selected libraries
- `GSE138709_patient_tissue_compartment_means.csv` - patient/tissue means
- `GSE138709_umap_celltypes.csv` - exported UMAP for figure generation
- `GSE138709_tumor_patient_pairs.csv` - tumor-only paired test inputs
- `GSE138709_tumor_patient_exact_tests.csv` - exact paired tests
- `GSE138709_patient_tissue_composition.csv` - tumor/adjacent cell counts
- `GSE181878_patient_tissue_compartment_means.csv` - one-patient data
- `GSE201425_patient_tissue_compartment_means.csv` - immune-enriched data
- `E6_marker_rationale.csv` - marker and label rationale
- `E6_source_checks.csv` - source hashes and patient counts
- `figure_s4/Figure_S4_patient_tissue_resolved.png` - 600-dpi review figure
- `figure_s4/Figure_S4_patient_tissue_resolved.pdf` - vector figure
- `figure_s4/Figure_S4_caption.md` - figure caption
- `figure1_context/Figure_1_context_corrected.pdf` - workflow with single-cell and protein steps labeled descriptive
- `figure1_context/Figure_1_context_corrected.png` - 600-dpi review raster
- `figure1_context/Figure_1_primary_corrected.pdf` - workflow distinguishing joint-high primary analysis from secondary HF models
- `figure1_context/Figure_1_primary_corrected.png` - 600-dpi review raster
- `main_figures/Figure_8_corrected.pdf` - lineage-level GSE138709 UMAP, dot plot and score panels
- `main_figures/Figure_9_corrected.pdf` - descriptive GSE181878 dot plot and score panels
- `main_figures/Figure_10_corrected.pdf` - immune-only GSE201425 dot plot and score panels

## Report
- `E6_summary.md` - audit conclusions
- `E6_Chinese_notes.md` - Chinese working summary

## Script
- `../e6_single_cell_audit.py` - reproducible data audit
- `../e6_patient_level_tests.R` - exact patient-level tests
- `../e6_figure_s4_patient_tissue.R` - reproducible figure
- `../e6_finalize_report.py` - final summary and caption
- `../patch_figure1_context_labels.py` - workflow label correction and DOCX synchronization
- `../patch_figure1_primary_labels.py` - joint-high workflow label correction and DOCX synchronization
- `../e6_main_figures.R` - corrected Figure 8-10 generation
- `../sync_e6_main_figures.py` - Figure 8-10 synchronization into the working DOCX
