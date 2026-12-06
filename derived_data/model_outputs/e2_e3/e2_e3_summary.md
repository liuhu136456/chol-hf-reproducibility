# E2/E3 analysis summary

Generated: 2026-11-23

## Definitions

- HF = within-cohort z(HS) + z(FS), analyzed as a continuous composite.
- Joint-high = HS and FS both at or above their cohort-specific medians.
- Joint-low = HS and FS both below their cohort-specific medians.
- All survival models are clinical-adjusted piecewise Cox models with the same
  24-month split, clinical covariates, complete-case frame, and fixed-effect
  inverse-variance pooling.

## E2: Does the principal phenotype hold in the joint-high group?

### Classification overlap

Among survival-analysis samples, HF-high and joint-high were related but not
interchangeable:

| Cohort | Both high | HF-high only | Joint-high only | Neither | Kappa |
|---|---:|---:|---:|---:|---:|
| ICGC | 28 | 9 | 6 | 72 | 0.695 |
| E-MTAB-6389 | 20 | 5 | 5 | 46 | 0.702 |
| TCGA-CHOL | 11 | 1 | 1 | 22 | 0.873 |

### Joint-high survival association

Joint-high versus joint-low, clinical-adjusted:

- 0-24 months: pooled HR 3.27 (95% CI 1.81-5.91; P<0.001; I2=0%)
- >24 months: pooled HR 0.55 (0.21-1.43; P=0.221; I2=0%)

Joint-high versus all other tumors:

- 0-24 months: pooled HR 1.93 (1.26-2.93; P=0.003; I2=0%)
- >24 months: pooled HR 0.83 (0.33-2.07; P=0.694; I2=0%)

Event counts by group:

| Cohort | Joint-high n/events | Joint-low n/events | Joint-high early events | Joint-low early events |
|---|---:|---:|---:|---:|
| ICGC | 36/24 | 36/19 | 21 | 12 |
| E-MTAB-6389 | 25/16 | 26/18 | 12 | 4 |
| TCGA-CHOL | 12/5 | 11/5 | 4 | 1 |

### Joint-high microenvironment

Joint-high versus joint-low consistently showed higher MCP-counter fibroblast
and monocytic-lineage scores in all three cohorts after within-cohort BH
adjustment. ESTIMATE stromal score was higher in all cohorts, reached FDR<0.05
in E-MTAB-6389 and TCGA-CHOL, and was nominal only in ICGC (FDR=0.070).

TIDE exclusion and dysfunction scores were not consistently elevated.
TIDE TAM-M2 was lower in joint-high tumors in all three cohorts.
MCP-counter CD8 T-cell scores were not consistently different.

## E3: Does ferroptosis add prognostic information beyond hypoxia?

### Piecewise nested-model tests

Adding FS to a clinical-adjusted piecewise HS model did not improve model fit:

- ICGC: P=0.087
- E-MTAB-6389: P=0.575
- TCGA-CHOL: P=0.240
- Fisher combined: P=0.183

Adding HS to an FS model did improve fit (Fisher P=0.002), indicating that the
signal is predominantly associated with hypoxia rather than ferroptosis.

### Optimism-corrected C-index

With 500 bootstrap resamples per cohort and the same complete-case cohort:

| Cohort | Clinical + HS | Clinical + HF | Clinical + HS + FS |
|---|---:|---:|---:|
| ICGC | 0.604 | 0.635 | 0.628 |
| E-MTAB-6389 | 0.717 | 0.675 | 0.702 |
| TCGA-CHOL | 0.556 | 0.588 | 0.550 |

Increment over Clinical + HS:

- ICGC: +0.026 (bootstrap 95% CI +0.002 to +0.052)
- E-MTAB-6389: -0.005 (-0.053 to +0.004)
- TCGA-CHOL: +0.005 (-0.042 to +0.096)

The direction is inconsistent across cohorts. There is no reproducible
incremental discrimination from adding the ferroptosis component.

## Interpretation and required manuscript decision

1. The median-defined joint-high phenotype does show the principal early
   survival and stromal/myeloid association. Co-activation may therefore remain
   the exposure, but the primary model must use the joint-high contrast rather
   than silently substituting the additive HF score.
2. HF should be described as a secondary composite transcriptional score, not
   as equivalent to joint-high co-activation.
3. The manuscript must state that the ferroptosis component did not provide
   reproducible incremental prognostic value beyond hypoxia.
4. Do not claim biological synergy.
5. The strong joint-high versus joint-low early HR must be balanced against
   small group sizes, only 10-41 events in the two-group contrasts, and a
   non-significant TCGA estimate.
