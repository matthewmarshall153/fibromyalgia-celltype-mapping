# Phase 2 analysis plan: fibromyalgia, genetic overlap, and causal direction

**Status:** FINAL v1.0, committed and git-tagged `plan-v1` before any MR was run. Any change made after seeing MR results will be listed under "Deviations" at the bottom, with the reason.

## Question

Fibromyalgia's genetics overlap heavily with pain, psychiatric and metabolic traits. The source GWAS (Kerrebijn et al. 2026) raises, but does not resolve, whether that overlap reflects a shared central nervous system vulnerability or effects that arrive secondarily through comorbidities such as obesity.

This phase asks, in three parts: 1. **Genetic correlation.** Do we reproduce the paper's correlations with pain, psychiatric and digestive traits, and how large is the overlap with BMI and chronic pain? 2. **Causal direction (MR).** Does genetic liability to a candidate exposure predict fibromyalgia risk? 3. **Independence (multivariable MR).** Which exposures retain an effect when considered jointly?

## Data and overlap handling

- **Fibromyalgia GWAS:** the paper's European-only analyses (GWAS Catalog GCST90838603-GCST90838628). The study provides leave-one-cohort-out versions. For every exposure we use the version that removes the cohort(s) it shares people with:
  - FinnGen-derived traits: `GCST90838609` (European, leave-FinnGen-out).
  - UK-Biobank-derived traits: `GCST90838615` (European, leave-UK-Biobank-out).
  - Other exposures: the leave-out version matching the cohorts named in each study's methods (to confirm). The cohort identity of each leave-out file was inferred from sample size arithmetic against the paper's Figure 1 (exact for FinnGen, deCODE, Copenhagen, Estonian, Intermountain, MGB).
- **Overlap diagnostic.** For every exposure-outcome pair, the LD score regression cross trait intercept is reported as an empirical check for sample overlap (near 0 = no detectable overlap; positive = shared participants or shared confounding). Milestone 2: fibromyalgia (leave-FinnGen-out) against FinnGen traits gave intercepts of about 0 (-0.004 to 0.002, SE about 0.005), whereas FinnGen traits against each other gave 0.05 to 0.22. Milestone 3: multisite chronic pain 0.008 (SE 0.0065); BMI 0.020 (SE 0.0094), a slight possible residual overlap that goes in the limitations. As a yardstick, multisite chronic pain against BMI, which share UK Biobank participants, gave 0.097 (SE 0.010). Residual overlap that cannot be removed is stated in the write up.
- **Exposure sources**
  - **Multisite chronic pain** (Johnston et al. 2019, PLoS Genetics; Glasgow data repository, CC BY 4.0): BOLT-LMM GWAS of the number of chronic pain sites (0-7) in 387,649 UK Biobank participants, a quantitative trait under an infinitesimal model, so the infinitesimal model P value (P_BOLT_LMM_INF) is used with BETA. UK Biobank only, so paired with `GCST90838615`. *Import check result:* SNP heritability was 7.4% against the paper's 10.2%, and the cause is unresolved. A sensitivity analysis using the non-infinitesimal P value gave identical results (heritability 7.4%, correlation with fibromyalgia 0.79), so the choice of statistic does not explain the gap. The LD score regression intercept (1.031 vs the paper's 1.025), the overlap intercept (0.008) and the correlation were as expected. The discrepancy affects neither the genetic correlation (scale-invariant) nor MR (which uses effect sizes and standard errors, not N).
  - **BMI** (Yengo et al. 2018, GIANT + UK Biobank; file `Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED`): columns include SNP, tested allele, other allele, BETA, SE, P, per-SNP N; genome build hg19; allele frequency taken from the Health and Retirement Study. Includes UK Biobank, so paired with `GCST90838615`. Import check: SNP heritability 20.9% (plausibility against published BMI heritability to be cited).
  - **Insomnia** (Watanabe et al. 2022, UK Biobank European file from the CTG lab; the public files exclude 23andMe): UK Biobank only, so paired with `GCST90838615`. Columns, sample size and build to be confirmed from the file's README.
  - **Depression (MR source: FinnGen R13 endpoint F5_DEPRESSIO,** 61,203 cases and 432,672 controls**).** The PGC source (`mdd2018_noUKBB`, figshare; terms accepted; data not redistributed) was evaluated first and **failed acceptance criterion 4**: 49 candidate SNPs collapsed to 2 independent loci. The criterion was not relaxed. Instead a second source, FinnGen depression, was evaluated under the identical rule (this used only exposure data, no fibromyalgia results): 2,499 candidates, 32 independent loci, all with F \>= 10, so it passes. It is paired with `GCST90838609` (European, leave-FinnGen-out), which shares no participants with FinnGen. The PGC depression data are used for genetic correlation only (paired with the leave-deCODE-out file `GCST90838610`), where the number of loci does not matter. A caveat is that 63 of the 2,499 candidate SNPs were absent from the clumping reference panel, which can only lower the instrument count slightly.
  - **Low back pain, IBS, PTSD (FinnGen R13 endpoints; few instruments):** genetic correlation only.

## Part 1: genetic correlation

- LD score regression through GenomicSEM (R), European LD scores, HapMap3 SNPs.
- Validation (completed): heritability 11.6% (SE 0.5) against the paper's 10.4%; correlations with FinnGen R13 endpoints using the leave-FinnGen-out file: low back pain 0.75 (paper 0.75), IBS 0.71 (0.70), depression 0.63 (0.63), insomnia 0.48 (0.47), PTSD 0.81 (0.78). All five exceed the Bonferroni threshold (0.05 / 5 = 0.01).
- With the leave-UK-Biobank-out file: multisite chronic pain 0.79 (SE 0.034), BMI 0.22 (SE 0.021).

## Part 2: Mendelian randomization

- **Direction:** exposure -\> fibromyalgia is primary. Fibromyalgia -\> exposure is secondary (see below).
- **Exposures:** BMI, multisite chronic pain, insomnia, depression. k is the number of exposures that meet the source acceptance criteria below, fixed and recorded before any MR is run (**k = 4**: BMI, multisite chronic pain, insomnia, depression via FinnGen; IVW threshold 0.05 / 4 = 0.0125).
- **Source acceptance criteria (fixed in advance):** (1) openly downloadable; (2) European ancestry;
  (3) effect allele, effect size, standard error and P available per SNP; (4) at least 10 independent genome-wide-significant instruments with F \>= 10; (5) its overlap with the fibromyalgia cohorts can be addressed with an available leave-one-out file or quantified with the cross trait intercept. An exposure that fails is reported as excluded, with the reason.
- **Instruments:** P \< 5e-8, single-nucleotide variants, F \>= 10 (F = (beta/SE)\^2). BMI: the published conditionally independent genome-wide-significant SNPs from the same study (COJO list), with effect sizes from the main summary statistics. All other exposures: LD clumping (r2 \< 0.001, 10,000 kb window) in a European reference panel with rsIDs. Palindromic variants with ambiguous strand are dropped.
- **Primary estimator:** inverse-variance weighted (random effects).
- **Sensitivity estimators:** MR-Egger, weighted median, weighted mode; Cochran's Q; MR-Egger intercept; leave-one-variant-out.
- **Directionality:** Steiger test using approximate outcome case and control counts for each leave-one-out file (derived by subtracting the removed cohort's counts from the paper's Figure 1), reported as supportive only because those counts are approximate.
- **Reverse MR (secondary):** fibromyalgia -\> each exposure, with instruments taken from the fibromyalgia file that does not overlap the exposure GWAS, reported with the number of instruments (expected to be small).
- **Missing instruments:** proxies are added only if more than 15% of instruments are absent from the outcome file; otherwise missing SNPs are only counted and reported.
- **Multiple testing:** Bonferroni across the k exposures.
- **Decision rule (fixed in advance):**
  - *Supportive evidence* = primary IVW P \< 0.05 / k, same direction in at least two of the three sensitivity estimators, and no significant MR-Egger intercept.
  - *Inconclusive* = anything else. Inconclusive results are reported in full, not dropped.

## Part 3: multivariable MR

- Candidate set: the exposures accepted in Part 2 (final set depends on instrument overlap between them).
- Conditional F-statistics reported. Interpretation limited to which exposures keep an independent effect, not to magnitudes of causal effect.

## Reporting commitments

- All tested exposures are reported, including null results and exclusions.
- Forest plots and a table of every estimate, with the number of instruments used.
- Limitations stated: sample overlap, instrument pleiotropy, ICD-coded fibromyalgia, European-only ancestry, and the usual MR assumptions.
- No claim of causation: results are described as evidence consistent or inconsistent with a causal effect under the assumptions.

## Instrument counts (exposure data only, recorded before any MR)

| Exposure | Candidates (P \< 5e-8) | Independent loci | F \>= 10 | Rule met |
|---------------|---------------|---------------|---------------|---------------|
| Multisite chronic pain | 1,502 | 39 | 39 | yes |
| Insomnia | 402 | 13 | 13 | yes |
| Depression, PGC | 49 | 2 | 2 | no (excluded from MR) |
| Depression, FinnGen | 2,499 | 32 | 32 | yes |
| BMI | 941 listed (COJO) | 941 found; 698 with P \< 5e-8 | 698 | yes |

For BMI, 243 of the 941 published COJO SNPs have marginal P \>= 5e-8 in the main summary statistics (they are independent only in the joint model) and are not used, in keeping with the P \< 5e-8 rule.

## To confirm before freezing

- [x] Multisite chronic pain source (file, columns, N, scale) verified
- [x] BMI source (file, columns, build) verified from the published README
- [x] Insomnia: file columns and N verified from the file header and README
- [x] Depression: PGC fails the rule; FinnGen passes and pairs with `GCST90838609`
- [x] Clumping reference panel has rsIDs and PLINK runs (1000 Genomes EUR, rsIDs, PLINK 1.9)
- [x] BMI instrument count: 698 (rule met)
- [x] The value of k: 4

## Deviations and clarifications

Entries below were written after plan-v1 was tagged. Each says when it was written relative to the results seen.

- **Univariable MR (BMI, multisite pain, insomnia, FinnGen depression) was run exactly as written above.** Results are reported in full (see the results section of the write up), including insomnia, which did not meet the decision rule and is reported as inconclusive.
- **Multivariable MR design (written after the univariable results, before any multivariable MR was run).** Part 3 said the final set depends on instrument overlap. BMI, multisite pain and insomnia all pair with the leave-UK-Biobank-out file `GCST90838615`, so they enter one model. FinnGen depression needs the leave-FinnGen-out file `GCST90838609`, and no fibromyalgia file excludes both cohorts, so depression is not entered and stays a univariable result. The union of instruments is LD-pruned (r2 \< 0.001, 10,000 kb) before the model is fitted. Estimator: IVW multivariable MR; conditional F-statistics reported with the covariance between exposure estimates set to 0 (approximate).
- **Approximate case and control counts for Steiger (written before the Steiger test was run).** The GWAS Catalog metadata for the leave-out files gives only the total sample size, not cases and controls. Counts are therefore approximated from each file's per-SNP `n` and `n_eff` columns (treating the file as a single study: n_eff = 4 n p (1 - p)). The test remains supportive only.
- **Reverse MR for BMI uses proxies (written after the reverse MR was first run, before the proxy step).** Only 3 of 12 fibromyalgia instruments are present in the BMI summary statistics file, which exceeds the plan's 15% missing threshold, so proxies are added as the plan specifies: r2 \>= 0.8 in 1000 Genomes EUR within 500 kb, present in the BMI file, non-palindromic, phased to the instrument's effect allele. The first run (3 instruments, no proxies) is kept in the log and reported alongside.
