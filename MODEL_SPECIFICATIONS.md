# Model specifications

## Outcome and time origin

- Outcome: overall survival, death from any cause; survivors censored at last
  follow-up.
- E-MTAB-6389 and TCGA-CHOL: diagnosis as the source-defined time origin.
- ICGC/GSE89749: the public records do not explicitly define the origin; no
  diagnosis-or-surgery claim is made.

## Primary exposure

The primary individual-level exposure is median-defined
`joint-high` (HS-high/FS-high) versus `joint-low` (HS-low/FS-low).
The additive score `HF = z(HS) + z(FS)` is a secondary composite exposure.

## Survival models

- Cox models include an interval term for the post hoc 24-month horizon.
- Primary report: 0-24 and greater-than-24-month hazard ratios, clinical
  adjustment, and cohort-specific plus pooled estimates.
- Clinical covariates: ICGC sex, age and anatomical subtype; E-MTAB sex and
  vascular invasion; TCGA age and AJCC Stage IV versus Stage I-III.
- Sensitivity models additionally adjust for ESTIMATE stromal score or
  MCP-counter fibroblast score.
- The proportional hazards assumption was assessed with `cox.zph`.
- RMST differences at 24 months are reported without covariate adjustment in
  the supplied cohort-specific tables.

## Multiplicity and interpretation

The 24-month horizon is post hoc. Alternative horizons from 12 to 36 months
are sensitivity analyses. Pooled estimates use inverse-variance fixed-effect
meta-analysis where specified. Tests comparing additive HS or FS components
are different model contrasts and are not direct HS-versus-FS interaction
tests.

## Cell-line context

GDSC AAC values are descriptive in vitro data from a mixed biliary-tract panel
of three cholangiocarcinoma and two gallbladder carcinoma lines. They were not
linked quantitatively to HF, and they do not support patient treatment
selection or ICI-response prediction.
