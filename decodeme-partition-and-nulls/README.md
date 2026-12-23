# DecodeME Conditional Heritability Partition and Germline Null Checks

> **Research use only — not clinical advice:** Exploratory analyses of public summary statistics; hypothesis-generating, not clinical or diagnostic guidance.

**Status:** **Null check** | **Kind of evidence:** Public GWAS summary-statistics heritability partitioning and candidate-variant lookups | **Sample sizes on this page:** DecodeME, MVP, fibromyalgia, FinnGen R13 depression, and UK Biobank education (461,457 participants) | **Seen in a second dataset in this repository:** Yes (across DecodeME and MVP for conditional heritability and candidate-gene nulls)  
**Verdict summary (Null check):** Germline candidate nulls (`TRPM3`, `IDO2`, `MTHFR`) hold; conditional heritability subtraction (~1/3 remaining) is exploratory and should not be read as "pure ME".
**Access:** Public summary statistics and expression atlases only (zero controlled-access data).  
**Sources:** [DecodeME](https://osf.io/rgqs3/files/osfstorage), Kerrebijn (2026 FM), FinnGen R13 Depression, [Loh 2018 UKB Education](https://www.ebi.ac.uk/gwas/studies/GCST90029013) (`GCST90029013`), HPA Monaco / Siletti ([`DETAILS.md`](DETAILS.md)).

## Summary

Much inherited ME/CFS risk overlaps genetically with fibromyalgia and depression, and volunteer studies can also reflect participation traits. We estimate how much ME/CFS heritability remains after linearly removing fibromyalgia, depression, and education signals, check how correlated conditions behave afterward, and test three popular germline hypotheses (`TRPM3`, `IDO2`, `MTHFR`). Roughly one-third of heritability remains after subtraction, while all three germline hypotheses are null in DecodeME. Because linear subtraction removes correlated conditions by construction and injects sampling noise into single variants, separating shared risk from causal biology remains open.

## Main findings

Linearly removing fibromyalgia, depression, and UK Biobank years of education (Loh 2018, `GCST90029013`, 461,457 participants) leaves 32.3% ± 6.7% of DecodeME heritability (share Z = 4.8; residual `h²` Z = 5.98; 34%–37% across LD references, 95% CIs ~20%–48%; 25%–51% across trait sets; 36.1% DecodeME+MVP; 37.5% infectious onset). Comparable subtraction leaves ~50% of fibromyalgia and ~35% of depression. Education alone is uncorrelated with ME/CFS (+0.003 ± 0.028) and removes ~10 points only after fibromyalgia (a suppressor effect consistent with volunteer bias or the education part of fibromyalgia).

The residual outcome (`CFS2_minus_FM_MDD_EA` = `DecodeME + MVP` − 0.9394 × FM − 0.1061 × MDD − 0.3590 × UKB Education on a standardized per-SNP scale across 6.84 million SNPs) reproduces exactly and has **0 variants below p = 5e-8** (vs. 142 unadjusted; with removed traits at zero, a variant needs unadjusted p near 3e-10 to clear 5e-8 in the residual). Across its 22 independent leads at p < 1e-5, 14 of 22 have no unadjusted p < 1e-5 nearby and fibromyalgia z reverses sign at 21 of 22 (observed mean -2.10 against -2.4 to -2.5 expected from selection alone under the null; overall list z about +2 on the ME/CFS side of chance). Selecting loci from the residual therefore pushes fibromyalgia statistics to the opposite sign by arithmetic and is not evidence of specificity. In the scripted 4-trait model, the four top remaining known DecodeME loci (`UNC13C`, `BTN3A2`, `H4C6`, `CA10`) leave only `rs7165327` (238 kb from `UNC13C`, nearest gene) bordering 5e-8 while `BTN3A2` and `H4C6` sit in the excluded chr6 MHC. Per-variant residuals inherit 32%–40% comparator noise, correlate -0.44 to -0.52 with FM Z-scores, and create mirror contamination in unsigned gene tests (r = +0.402 with FM, superseding our earlier astrocyte check; [`../striatal-eccentric-msn-genetics/`](../striatal-eccentric-msn-genetics/)).

After linear removal of FM, depression, and education, raw genetic correlations drop toward zero or below for migraine, IBS, heavy menstrual bleeding (similar in men +0.347 and women +0.350), endometriosis (+0.139 ± 0.08 in Rahmioglu, not shown zero), and exercise traits (`VO2max`, grip, lean mass, heart rate). Because fibromyalgia correlates +0.59 to +0.74 with these traits, subtraction lowers them by construction without showing causal direction or irrelevance. Domain bounds also find no `MitoCarta 3.0` enrichment (0/7 biobanks have `chrM`), ~0.6% (0.3%–1.0%) of heritability in the chr6 MHC, and zero false-discovery-rate (FDR) hits in external brainstem or barrier atlases ([`../neuronal-heritability-and-eqtls/`](../neuronal-heritability-and-eqtls/)).

| Check | Key result | Interpretation |
|---|---|---|
| Linear partition | 32.3% ± 6.7% left (25%–51%; 32.5% 4-trait) | ~1/3 unpredicted; 0 SNPs < 5e-8; 21/22 residual leads reverse FM z (-2.10) by selection |
| Comorbidities | Migraine +0.44 -> -0.03; IBS +0.58 -> -0.03 (UC -0.11); HMB -0.11 | Drops via FM overlap; endometriosis not shown zero |
| Exercise & activity | `VO2max`/grip residual ~0; activity MR OR ~4.2/SD | Overlap attenuates; accelerometer MR uninformative |
| `TRPM3` germline | HPA NK 0.0 nTPM; 5 SNPs OR 0.98–1.02 (0/3,249 Bonf) | Germline null; patch-clamp untested |
| `IDO2` & `MTHFR` | 4 SNPs OR 0.992–1.012; TOST within ±0.05 | Contrary to 2019 `IDO2` claim; metabolic model untested |

## What holds up and limits

Credit belongs to DecodeME (2025) and Maccallini (15 May 2026, doi:10.21203/rs.3.rs-9702020/v1). UKB education (`GCST90029013`) shares DecodeME controls, and MVP covariance depends on LD weights (z = 3.2 vs. 1.7–1.8). Bulk NK RNA does not test `TRPM3` patch-clamp, and additive-inferred `IDO2` recessive bounds (OR > 1.055–1.069 excluded) do not test metabolic models. A second internal statistical check re-derived the multi-trait LDSC heritability partition across three LD references and comparator sets; secondary comorbidity and exercise-MR bounds were not separately re-run here.

## Open questions and next checks

1. Does the ~32% remainder replicate in clinical cohorts sharing zero controls with UK Biobank?
2. Can non-UK MR clarify the suggestive ME/CFS-to-migraine signal (1e-5 tier, q = 0.0001–0.03) and endometriosis (+0.139 ± 0.08)?
3. Better-instrumented activity GWASs are needed to test activity direction (MDE OR ~4.2/SD).

## Reproduce

Fast mode auto-downloads HPA tables (<1 min); full mode runs the LDSC partition. Details: [`DETAILS.md`](DETAILS.md).

```bash
python reproduce.py --decodeme-dir /path/to/decodeme   # full mode adds --ldsc-dir & comparator files
```
