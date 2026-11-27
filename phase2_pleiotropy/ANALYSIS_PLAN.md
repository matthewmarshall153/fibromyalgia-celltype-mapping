# Phase 2 analysis plan: fibromyalgia, genetic overlap, and causal direction

**Status:** DRAFT v0.2. To be finalised and committed (and git-tagged `plan-v1`) **before any
Mendelian randomization (MR) is run**. Any change made after seeing MR results will be listed under
"Deviations" at the bottom, with the reason.

## Question

Fibromyalgia's genetics overlap heavily with pain, psychiatric and metabolic traits. The source GWAS
(Kerrebijn et al. 2026) raises, but does not resolve, whether that overlap reflects a shared central
nervous system vulnerability or effects that arrive secondarily through comorbidities such as obesity.

This phase asks, in three parts:
1. **Genetic correlation.** Do we reproduce the paper's correlations with pain, psychiatric and
   digestive traits?
2. **Causal direction (MR).** Does genetic liability to a candidate exposure predict fibromyalgia risk?
3. **Independence (multivariable MR).** Which exposures retain an effect when considered jointly?

## Data and overlap handling

- **Fibromyalgia GWAS:** the paper's European-only analyses (GWAS Catalog GCST90838603-GCST90838628).
  The study provides leave-one-cohort-out versions. For every exposure we use the version that removes
  the cohort(s) it shares people with:
  - FinnGen-derived traits: `GCST90838609` (European, leave-FinnGen-out).
  - UK-Biobank-derived traits: `GCST90838615` (European, leave-UK-Biobank-out).
  - Other exposures: leave-out version chosen after checking each study's cohort list (to confirm).
- **Exposure / correlation traits** (sources to be verified for open access, ancestry and build):
  low back pain, IBS, depression, insomnia, PTSD (FinnGen R13 endpoints for genetic correlation);
  BMI, multisite chronic pain, insomnia, depression (large GWASs for MR).
- Residual overlap that cannot be removed will be stated explicitly in the write-up.
- **Overlap diagnostic.** For every exposure-outcome pair, the LD score regression cross-trait intercept
  is reported as an empirical check for sample overlap (near 0 = no detectable overlap; positive = shared
  participants). In Milestone 2, fibromyalgia (leave-FinnGen-out) against the FinnGen traits gave
  intercepts of about 0 (-0.004 to 0.002, SE about 0.005), whereas the FinnGen traits against each other
  gave 0.05 to 0.22.
- **Multisite chronic pain** (Johnston et al. 2019, PLoS Genetics; Glasgow data repository, CC BY 4.0):
  BOLT-LMM GWAS of the number of chronic pain sites (0-7) in 387,649 UK Biobank participants, treated as a
  quantitative trait under an infinitesimal model, so the infinitesimal-model P value is used with BETA.
  UK Biobank only, so it is paired with `GCST90838615` (leave-UK-Biobank-out). The paper's own SNP
  heritability (10.2%) and LD score regression intercept (1.025) are used as import checks.

## Part 1: genetic correlation

- LD score regression through GenomicSEM (R), European LD scores, HapMap3 SNPs.
- Validation (completed): heritability 11.6% (SE 0.5) against the paper's 10.4%; correlations with FinnGen
  R13 endpoints using the leave-FinnGen-out file: low back pain 0.75 (paper 0.75), IBS 0.71 (0.70),
  depression 0.63 (0.63), insomnia 0.48 (0.47), PTSD 0.81 (0.78). All five exceed the Bonferroni threshold
  (0.05 / 5 = 0.01).
- Multiple testing: Bonferroni across all correlations tested in this part.

## Part 2: Mendelian randomization

- **Direction:** exposure -> fibromyalgia is primary. Fibromyalgia -> exposure is secondary and only
  attempted where instruments are adequate.
- **Instruments:** P < 5e-8, LD-clumped (r2 < 0.001, 10,000 kb window, European reference), single
  nucleotide variants; palindromic variants with ambiguous strand dropped.
  Instrument strength reported as per-SNP and overall F-statistics; weak instruments (F < 10) noted.
- **Primary estimator:** inverse-variance weighted (random effects).
- **Sensitivity estimators:** MR-Egger, weighted median, weighted mode; Cochran's Q heterogeneity;
  MR-Egger intercept; leave-one-variant-out; Steiger directionality.
- **Multiple testing:** Bonferroni across the number of exposures tested (k to be fixed here).
- **Decision rule (fixed in advance):**
  - *Supportive evidence* = primary IVW P < 0.05 / k, same direction in at least two of the three
    sensitivity estimators, and no significant MR-Egger intercept.
  - *Inconclusive* = anything else. Inconclusive results are reported in full, not dropped.

## Part 3: multivariable MR

- Candidate set: BMI, insomnia, depression, multisite chronic pain (final set depends on instrument
  availability after Part 2).
- Conditional F-statistics reported. Interpretation limited to which exposures keep an independent
  effect, not to magnitudes of causal effect.

## Reporting commitments

- All tested exposures are reported, including null results.
- Forest plots and a table of every estimate, with the number of instruments used.
- Limitations stated: sample overlap, instrument pleiotropy, ICD-coded fibromyalgia, European-only
  ancestry, and the usual MR assumptions.
- No claim of causation: results are described as evidence consistent or inconsistent with a causal
  effect under the assumptions.

## To confirm before freezing

- [x] Multisite chronic pain source (file, columns, N, scale) verified
- [ ] Source, ancestry, genome build and cohort list for BMI, insomnia and depression exposure GWASs
- [ ] Which fibromyalgia leave-out file pairs with each exposure
- [ ] How clumping will be done (local reference panel vs an online service)
- [ ] The value of k (number of exposures) for the Bonferroni threshold

## Deviations

*(none yet)*
