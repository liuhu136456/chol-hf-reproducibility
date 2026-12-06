# Analysis run order

1. Retrieve the source datasets from the accessions in `SOURCE_DATA.md`.
2. Review `code/R_by_step/R_CODE_INDEX.csv`.
3. Run Step 01 to preprocess the source matrices and construct controls.
4. Run Step 02 to construct gene sets and perform differential-expression and
   enrichment analyses.
5. Run Step 03 to reproduce the ferroptosis gene-set audit.
6. Run Step 04 to calculate HS and FS and construct the selected exposure
   tables.
7. Run Step 05 for discovery, piecewise, joint-high, incremental and stromal
   survival models.
8. Run Steps 06 and 07 for tumor-microenvironment and WGCNA/regulatory
   analyses.
9. Run Steps 08 and 09 for single-cell contextual and descriptive GDSC
   analyses.

Some original scripts contain the frozen Windows working paths used during the
analysis. Their comments identify the corresponding input and output. Portable
path configuration is documented in `ENVIRONMENT.md`.
