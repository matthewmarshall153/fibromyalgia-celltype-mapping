# Phase 2: Is fibromyalgia's genetic overlap shared biology, or downstream of comorbidities?

Phase 2 of the [fibromyalgia project](../README.md). Phase 1 asked *where in the human brain* fibromyalgia's genetic signal acts. Phase 2 asks *what that signal is shared with*, and whether the overlap with pain, psychiatric and metabolic traits looks like shared biology or like effects that arrive through comorbidities such as obesity.

Everything here is computed from public GWAS summary statistics, in R.

## Summary

- **Genetic correlation.** I reproduced the source paper's correlations (low back pain 0.75, IBS 0.71, depression 0.63, insomnia 0.48, PTSD 0.81) and added multisite chronic pain (0.79), insomnia from UK Biobank (0.52), depression from PGC (0.64) and BMI (0.22).
- **Mendelian randomization (MR), exposure -\> fibromyalgia.** Under a decision rule fixed before any MR was run, multisite chronic pain, depression and BMI met the "supportive evidence" criteria. Insomnia did not and is reported as inconclusive.
- **The reverse direction also shows signal** for pain, insomnia and depression (fibromyalgia -\> exposure), which fits shared genetic liability better than a one way causal chain.
- **Multivariable MR.** When BMI, multisite pain and insomnia are modeled together, BMI's effect disappears (OR 0.99) while multisite pain's stays large (OR 3.30, from 3.62). BMI's association with fibromyalgia is not independent of pain related genetics. Instruments for pain and insomnia are weak in this model (conditional F 3.1 and 2.3), so I interpret it as *which exposures keep a signal*, not as effect sizes.
- **No causal claim.** All results are "consistent with / not consistent with a causal effect under MR assumptions". Multisite chronic pain is close to fibromyalgia as a phenotype, so its association mostly reflects shared pain biology.

## Why this design

MR is relatively easy to run but can be easy to over interpret. The choices below were made to try to keep the analysis honest:

1.  **No sample overlap.** The source GWAS provides leave-one-cohort-out versions of the fibromyalgia results. Each exposure is paired with the version that removes the cohort it shares participants with (UK Biobank for BMI, pain and insomnia; FinnGen for FinnGen depression). The cohort identity of each file was inferred from sample-size arithmetic. LD score regression cross-trait intercepts are reported as an empirical overlap check (all about 0 except BMI, 0.020, SE 0.009).
2.  **A frozen plan.** [`ANALYSIS_PLAN.md`](ANALYSIS_PLAN.md) (v1.0) fixed the data sources, the instrument rules, the estimators, the multiple-testing threshold and the decision rule before any MR was run (commit `a21abd9`, tag `plan-v1`). That commit was pushed to GitHub only after the analysis, so the timing rests on the local git history rather than an independent timestamp. Anything decided afterwards is listed under "Deviations and clarifications" in the plan, with the point at which it was decided.
3.  **Source acceptance rules.** An exposure needs at least 10 independent genome-wide significant instruments with F \>= 10. The PGC depression GWAS gave only 2, so it fails and was not rescued by relaxing the rule. FinnGen depression was evaluated under the identical rule (32 instruments) and used instead. The PGC data are used for the correlation only.
4.  **Report everything.** Null, inconclusive and failed results are all shown.

## Data

| Role | Source | Notes |
|------------------------|------------------------|------------------------|
| Fibromyalgia (outcome) | Kerrebijn et al., *Nat Med* 32, 3060-3070 (2026); GWAS Catalog GCST90838603-GCST90838628 | European-only analyses; leave-one-cohort-out files `GCST90838609` (no FinnGen) `GCST90838615` (no UK Biobank) and `GCST90838610` (no deCODE); `GCST90838603` for heritability |
| Multisite chronic pain | Johnston et al. 2019, *PLoS Genet* | BOLT-LMM, number of pain sites (0-7), N = 387,649, UK Biobank |
| BMI | Yengo et al. 2018 (GIANT + UK Biobank) | Independent instruments from the study's published COJO list |
| Insomnia | Watanabe et al. 2022, UK Biobank European file | 109,548 cases, 277,440 controls |
| Depression (MR) | FinnGen R13, `F5_DEPRESSIO` | 61,203 cases, 432,672 controls |
| Depression (correlation) | PGC MDD, no 23andMe, no UK Biobank (Wray et al. 2018; Howard et al. 2019) | Not redistributed (terms of use); stays in a git-ignored folder |
| LD reference | 1000 Genomes European panel (MAGMA reference, rsIDs); `eur_w_ld_chr` LD scores and HapMap3 list |  |

No raw data are in this repository. See [Reproducing this](#reproducing-this).

## Methods

- **Heritability and genetic correlation.** LD score regression in GenomicSEM, HapMap3 SNPs, European LD scores. Fibromyalgia SNP heritability was 11.6% (paper: 10.4%), intercept 1.012.
- **Instruments.** P \< 5e-8, single-nucleotide variants, F = (beta/SE)\^2 \>= 10, LD clumping with PLINK 1.9 (r2 \< 0.001, 10,000 kb). BMI uses its published conditionally independent SNPs. Palindromic variants without an allele frequency are dropped.
- **MR (TwoSampleMR).** Inverse-variance weighted (primary); MR-Egger, weighted median and weighted mode (sensitivity); Cochran's Q; Egger intercept; leave-one-out.
- **Decision rule.** *Supportive evidence* needs IVW P \< 0.05 / 4 = 0.0125, the same direction in at least 2 of the 3 sensitivity estimators, and a non-significant Egger intercept. Otherwise *inconclusive*.
- **Steiger directionality.** Supportive only, because fibromyalgia case and control counts are approximated from each file's per-SNP `n` and `n_eff`, with an assumed 2% prevalence.
- **Reverse MR** (fibromyalgia -\> exposure), secondary. For BMI only 3 of 12 instruments were in the BMI file, so proxies were added as the plan specifies (r2 \>= 0.8, phased to the effect allele).
- **Multivariable MR.** BMI + multisite pain + insomnia against the leave-UK-Biobank-out file, on the LD-pruned union of instruments (271 SNPs). FinnGen depression cannot enter because no fibromyalgia file excludes both UK Biobank and FinnGen.

## Results

### 1. Genetic correlation with fibromyalgia

![Genetic correlations](figures/fig0_genetic_correlations.png)

| Trait | rg (SE) | Source | Overlap intercept (SE) |
|---|---|---|---|
| Low back pain | 0.75 (0.036) | FinnGen R13 | 0.002 (0.006) |
| Irritable bowel syndrome | 0.71 (0.052) | FinnGen R13 | -0.004 (0.005) |
| Depression | 0.63 (0.035) | FinnGen R13 | 0.002 (0.006) |
| Insomnia | 0.48 (0.039) | FinnGen R13 | -0.003 (0.006) |
| PTSD | 0.81 (0.073) | FinnGen R13 | -0.004 (0.005) |
| Multisite chronic pain | 0.79 (0.034) | UK Biobank | 0.008 (0.007) |
| Insomnia | 0.52 (0.035) | UK Biobank | 0.010 (0.006) |
| Depression | 0.64 (0.041) | PGC | 0.004 (0.006) |
| BMI | 0.22 (0.021) | GIANT + UK Biobank | 0.020 (0.009) |

My FinnGen correlations match the paper's within 0.04 (low back pain 0.75 vs 0.75, IBS 0.71 vs 0.70, depression 0.63 vs 0.63, insomnia 0.48 vs 0.47, PTSD 0.81 vs 0.78). The BMI intercept suggests a little residual overlap, noted in the limitations. As a yardstick, multisite pain against BMI, which share UK Biobank participants, gave an intercept of 0.097.

### 2. Instruments and acceptance

| Exposure | Candidates | Independent loci (F \>= 10) | Rule met |
|----|----|----|----|
| BMI | 941 listed | 698 | yes |
| Multisite chronic pain | 1,502 | 39 | yes |
| Insomnia | 402 | 13 | yes |
| Depression, FinnGen | 2,499 | 32 | yes |
| Depression, PGC | 49 | 2 | no (excluded from MR) |

### 3. Forward MR: exposure -\> fibromyalgia

Effects are log-odds of fibromyalgia per unit of each exposure as coded in its source GWAS (per pain site, per standard deviation of BMI, per log-odds of liability), so they are not comparable across rows.

| Exposure | SNPs | IVW OR (95% CI) | IVW P | Egger intercept P | Verdict |
|------------|------------|------------|------------|------------|------------|
| BMI | 674 | 1.26 (1.19-1.34) | 1.5e-14 | 0.055 | Supportive |
| Multisite chronic pain | 36 | 3.62 (2.77-4.75) | 9e-21 | 0.65 | Supportive |
| Depression (FinnGen) | 30 | 1.45 (1.30-1.61) | 4e-12 | 0.53 | Supportive |
| Insomnia | 13 | 1.39 (1.04-1.87) | 0.027 | 0.46 | Inconclusive (misses 0.0125) |

![Forward MR](figures/fig1_forward_mr.png)

Notes: heterogeneity is large for every exposure (BMI Q = 1453 on 673 df), which fits widespread pleiotropy. For BMI the estimates shrink from IVW 1.26 to about 1.1 in the pleiotropy-robust estimators (Egger and mode become non-significant), and the Egger intercept is borderline, so I describe it as supportive with caveats, not clean.

**Steiger.** For all four exposures the instruments explain more variance in the exposure than in fibromyalgia (BMI r2 0.069 vs 0.007; pain 0.0035 vs 0.0014; insomnia 0.0017 vs 0.0004; depression 0.0053 vs 0.0007), supporting the assumed direction.

### 4. Reverse MR: fibromyalgia -\> exposure (secondary)

| Outcome | Instruments | IVW P | Reading |
|------------------|------------------|------------------|------------------|
| Multisite chronic pain | 11 | 1.3e-8 | positive; MR-Egger near zero and imprecise (P = 0.83) |
| Insomnia | 10 | 6.6e-11 | positive in all four estimators; MR-Egger imprecise |
| Depression (FinnGen) | 9 | 4.5e-5 | positive in all four estimators; MR-Egger imprecise |
| BMI | 8 (3 direct + 5 proxies) | 0.18 | inconclusive: Q = 218 on 7 df, significant Egger intercept, Egger flips sign |

![Reverse MR](figures/fig2_reverse_mr.png)

Associations run in both directions for pain, insomnia and depression. That pattern is what shared genetic liability looks like, and it is why I do not read the forward results as one way causal effects.

### 5. Multivariable MR

![Multivariable MR](figures/fig3_multivariable_mr.png)

| Exposure               | Univariable OR | Multivariable OR (95% CI) | P     |
|------------------------|----------------|---------------------------|-------|
| BMI                    | 1.26           | 0.985 (0.90-1.07)         | 0.73  |
| Multisite chronic pain | 3.62           | 3.30 (2.50-4.34)          | 2e-17 |
| Insomnia               | 1.39           | 1.18 (1.02-1.37)          | 0.030 |

Conditional F-statistics: BMI 11.7, pain 3.1, insomnia 2.3.

## Interpretation

1.  **Fibromyalgia shares a lot of genetic architecture with pain, mood and sleep traits.** The MR signal for pain, mood and sleep runs in both directions, with overlapping cohorts removed.
2.  **BMI is the clearest "downstream" candidate, and its signal is not independent.** BMI predicts fibromyalgia on its own, but not once multisite pain is in the model.
3.  **Multisite pain carries the independent signal.** Its association likely reflects shared pain biology rather than a causal effect between two separate conditions.
4.  **I am not claiming causation.** MR rests on assumptions (relevance, independence, exclusion restriction) that horizontal pleiotropy can break, and heterogeneity is high throughout.

## Limitations

- Heterogeneity is significant for every forward exposure, which suggests pleiotropy; random effects IVW is used, and pleiotropy-robust estimators are reported next to it, but they are less powerful.
- Weak conditional instruments (F 3.1 and 2.3) in the multivariable model; the covariance between exposure estimates is set to 0, which is approximate because BMI and the pain GWAS share UK Biobank participants.
- Residual overlap: BMI's overlap intercept (0.020, SE 0.009) hints at a little remaining overlap with the leave-UK-Biobank-out file.
- Multisite pain is close to the outcome phenotype, so conditioning on it can absorb fibromyalgia relevant signal.
- Fibromyalgia is ICD-coded in the contributing cohorts, and all analyses are European ancestry only.
- Steiger counts are approximate (see Methods), so that test is supportive only.
- Clumping used a 503 person reference panel; sampling noise alone gives r2 around 0.002, so r2 \< 0.001 prunes aggressively. This costs some power.
- FinnGen depression's LD score regression intercept is 1.12, a bit high but common in very large case control GWAS; its instruments are genome-wide significant, so this does not change the MR.
- Multisite pain heritability in my import was 7.4% against 10.2% in the paper; the cause is unresolved. A sensitivity run with the non-infinitesimal P value gave the same numbers. It affects neither the genetic correlation (scale-invariant) nor MR.
- Four instruments for BMI reverse MR had no proxy at r2 \>= 0.8 and were treated as missing.

## Reproducing this

1.  Download the public files listed under Data into `phase2_pleiotropy/data/` (git-ignored). PGC depression requires accepting its terms; the data may not be redistributed.
2.  Environment: R 4.6, `GenomicSEM`, `TwoSampleMR`, `MVMR`, `data.table`, `ggplot2`; PLINK 1.9 (run in WSL for clumping); 1000 Genomes EUR reference with rsIDs.
3.  Run the scripts in `R/` from the project root, in order:

| Order | Script | Purpose |
|---|---|---|
| 1 | `01_fibro_h2.R` | Fibromyalgia heritability check |
| 2 | `02_genetic_correlations.R` | FinnGen correlations |
| 3 | `03_genetic_correlations_ukb.R`, `03b_mcp_sensitivity.R` | Multisite pain and BMI correlations; P-value sensitivity |
| 4 | `04_genetic_correlations_insomnia_depression.R` | Insomnia and PGC depression correlations |
| 5 | `05_instruments_prepare.R`, `clump_exposures.sh`, `05b_instruments_collect.R` | Instruments for pain, insomnia and PGC depression |
| 6 | `05c_finngen_depression.R`, `05d_bmi_instrument_count.R` | FinnGen depression instruments; BMI instrument count |
| 7 | `06_mr_bmi.R`, `07_mr_exposures.R` | Forward MR |
| 8 | `08a_mvmr_prepare.R`, `08b_mvmr.R` | Multivariable MR |
| 9 | `09_steiger.R` | Directionality test |
| 10 | `10a_reverse_prepare.R`, `10b_reverse_mr.R`, `10c_reverse_bmi_proxies.R`, then `10b` again | Reverse MR, then BMI proxies |
| 11 | `11_figures.R`, `12_figure_correlations.R` | Figures |

`helpers.R` holds the shared functions. Some scripts print a PLINK command to run in WSL before the next step; see the comments at the top of each. Result tables are in `results/`.

## Plan and deviations

The plan was frozen before MR (tag `plan-v1`). Changes after that, each written before the step it concerns was run, are in the plan's "Deviations and clarifications": the multivariable MR design (depression excluded), the Steiger case count approximation, and the BMI reverse-MR proxies.

## Use of AI assistance
I used Claude (Anthropic) to help plan the analysis and to write code and documentation. I ran the analyses, reviewed the outputs and am responsible for the results and any errors.

## References
- Kerrebijn et al. *Nat Med* 32, 3060-3070 (2026): fibromyalgia GWAS.
- Johnston et al. *PLoS Genet* (2019): multisite chronic pain.
- Yengo et al. *Hum Mol Genet* (2018): BMI.
- Watanabe et al. *Nat Genet* (2022): insomnia.
- Wray et al. *Nat Genet* (2018) and Howard et al. *Nat Neurosci* (2019): PGC depression.
- FinnGen release R13.
- Bulik-Sullivan et al. Nat Genet 47:291-295 and 47:1236-1241 (2015): LD score regression and genetic correlations.
- Hemani et al. *eLife* (2018): TwoSampleMR; Hemani, Tilling and Davey Smith *PLoS Genet* (2017): Steiger.
- Sanderson, Spiller and Bowden *Stat Med* (2021): conditional F-statistics for multivariable MR.
- Chang et al. *GigaScience* (2015): PLINK 1.9.
