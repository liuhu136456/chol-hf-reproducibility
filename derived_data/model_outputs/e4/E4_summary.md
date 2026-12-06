# E4 horizon and stromal sensitivity

## Primary exposure

The primary exposure is HS-high/FS-high versus HS-low/FS-low using
cohort-specific median cutoffs. Mixed HS/FS groups are excluded.
All survival analyses use one tumor per patient.

## 24-month post hoc cut

- Clinical-adjusted joint-high early HR: 3.24 (1.79-5.87); P <0.001; k=3; I2=0.0%.
- Additional ESTIMATE stromal adjustment: 2.77 (1.42-5.37); P 0.003; k=3; I2=0.0%.
- Additional MCP-counter fibroblast adjustment: 2.35 (1.21-4.57); P 0.012; k=3; I2=0.0%.
- Log-HR attenuation versus clinical adjustment: 13.5% for ESTIMATE stromal and 27.2% for MCP fibroblast.

## Alternative early horizons

- 12 months: 2.94 (1.21-7.13); P 0.017; k=2; I2=0.0%.
- 18 months: 3.39 (1.66-6.92); P <0.001; k=2; I2=0.0%.
- 24 months: 3.24 (1.79-5.87); P <0.001; k=3; I2=0.0%.
- 30 months: 2.82 (1.63-4.90); P <0.001; k=3; I2=0.0%.
- 36 months: 2.61 (1.54-4.44); P <0.001; k=3; I2=0.0%.

## Absolute risk at 24 months

- Pooled mortality risk difference: 33.3 percentage points (95% CI 18.1 to 48.5); NNH 3.0.

## Interpretation guardrails

- The 24-month cut was not prespecified; it is a post hoc clinical horizon.
- TCGA early joint-high HRs are not estimable at 12 and 18 months
  because the joint-low group has zero early deaths. Late joint-high
  HRs are not estimable at 30 and 36 months because the joint-high
  group has zero late deaths.
- At 24 months, TCGA contributes only five early deaths (four in
  joint-high and one in joint-low), so its HR is very imprecise.
- TCGA stage was reconstructed from the source AJCC field and analyzed
  as Stage IV versus Stage I-III. The legacy stage_simple field was not
  used because it mixed 'Stage I' with 'I' and omitted Stage II/III.
- Events per model parameter are below 10 in several cohort-specific
  models. Adjusted associations are exploratory, not definitive.
- Stromal adjustment attenuates but does not eliminate the early
  association. This supports residual confounding or mediator concerns
  rather than resolving them.
- The validation-only 24-month pooled estimate is driven mainly by
  E-MTAB-6389 (12 versus 4 early deaths); TCGA-CHOL (4 versus 1) is
  inconclusive. This is not validation of a prespecified exposure or
  horizon.

