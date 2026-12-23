# Dynamic Post-Exertion, Immune, and Cerebrospinal Fluid Replications

> **Research use only — not clinical advice:** Exploratory scientific analyses only; not medical or treatment advice.

**Status:** **Mixed** | **Kind of evidence:** Longitudinal exercise blood/platelet RNA-seq, dynamic 2-day CPET proteomics, muscle biopsy, spinal-fluid, and exercise MR checks | **Sample sizes on this page:** 111 paired exercise RNA-seq runs (25 blood donors, 6 platelet donors), 108–124 CPET proteomics participants, and 46 Long COVID participants | **Seen in a second dataset in this repository:** Yes (for blood RNA nulls across studies; no for the single-cohort 2-day CPET proteomics and Long COVID biopsy shifts)  
**Verdict summary (Mixed):** *Mixed — circulating splicing/virome, `COVID+` astrocyte, 0/1,359 dynamic CPET proteomics (1 cohort, powered ~0.6–0.7 SD), and 0/13 exercise MR nulls; nominal unreplicated tissue/fluid leads; open platform-metadata question in one public dataset.*
**Access:** Public + Controlled-access (`mapMECFS` / NIH)  
**Sources:** [Appelman 2024](https://doi.org/10.1038/s41467-023-44432-3), `GSE128078` ([Bouquet 2019](https://doi.org/10.1371/journal.pone.0212193)), `GSE236402`, `GSE214283`, `GSE251872`, `GSE227375` ([Gamer 2023](https://doi.org/10.3390/ijms241210255)), `GSE348931`, `ST003178`, `ST004667`, [`mapMECFS`](https://www.mapmecfs.org).

## Summary

This module checks what shifts in muscle, blood, immune cells, and spinal fluid during post-exertional malaise (PEM) and at rest across ME/CFS and Long COVID. Across 111 raw two-day exercise RNA-sequencing runs, we find no splicing program, no retrovirus activation, and zero reads for Epstein–Barr virus, HHV-6A, enteroviruses, or SARS-CoV-2. In one Long COVID exercise cohort, muscle succinate dehydrogenase (`SDH`) staining drops more after exertion (the authors' finding) and one-week plasma `FAICAR` rises, whereas resting spinal fluid shows no average endogenous shift while linking lower noradrenergic tone to higher methionine sulfoxide within patients.

## Main findings

Across 111 two-day exercise RNA-seq runs (2.00 billion read pairs; LoD 0.097 RPM blood, 0.050 platelets; `PhiX174` spike-in and commensal viral controls recovered), zero splicing, `HERV`, or `EBV`/`HHV-6A`/enterovirus/respiratory hits emerge; across five late-2026 studies (`Maguire`, `Choudhury`, `Laxton`, `Ma`, and this atlas), direct nucleic-acid evidence for systemic `EBV`/`HHV-6` reactivation is null. In realigned gene counts from `GSE128078` (Bouquet 2019, 25 women across Days 1, 2, 3, and 7), no donor-level gene passes 5% false-discovery control across cross-sectional or longitudinal exercise contrasts, and pooling repeated blood draws as independent inflates nominal p-values (λ = 1.61–1.98).

In Appelman et al.'s Long COVID with PEM cohort (46 participants), muscle `SDH` staining (mitochondrial density, not respirometry—succinate respiration is null, +0.13 SD) falls more after exertion (-0.80 SD [-1.37, -0.23], p = 0.007; q = 0.08/18, 0.40/284), attenuating with Week-1 steps (-0.271 log2 [-0.64, +0.10], p = 0.14, 23 vs 13) or peak power (-0.53 SD [-1.31, +0.25]). Muscle metabolites give 0/116 hits, blood lactate/pyruvate and muscle `FAICAR` 24-hour interactions are null under consistent log transforms (p = 0.78, 0.17), muscle co-variation reflects a 58% panel factor (only `FAD`–`NAD+` stands out, partial r = 0.77; blood xanthine links attenuate substantially under leave-one-out sensitivity checks), and 1-week plasma `FAICAR` rises (q = 0.004/284).

Bulk T-cell exhaustion fails externally, whereas tetramer scRNA-seq (`GSE348931`, 37 paired donors) shows 2.88x `PDCD1` and 4.03x `CTLA4` elevation in virus-specific CD8+ T cells (~100-fold diluted in bulk blood). Re-testing Walitt 2024's B-cell shift finds the naive-B score moving the same way in Cornell B cells (p = 0.071) and Nova women (p = 0.0051, q = 0.082), staying nominal (q = 0.098 excl. NIH; memory-B decline untested in RNA; NIH flow +0.80 SD, p = 0.017, flat on `SF-36 PF`). In NIH CSF (`ST003178`), zero endogenous metabolites pass FDR (exposome dimethyl sulfone q = 6.0e-6; `Kyn/Trp` p = 0.0043), while lower `DHPG` links to higher methionine sulfoxide in patients (partial rho = -0.719, q = 0.049) and lower `NAA` (+0.489, q = 0.026). Astrocytes (`ST004667`) respond to `IL-1β` (31/142 FDR) but show 0/142 for `COVID+` exosomes, and 0/13 forward exercise MR tests pass FDR (accelerometer MR uninformative, detectable OR ~4.2/SD).

| Domain | Source | Headline Result | Key Limit |
|---|---|---|---|
| CPET RNA-seq | `GSE128078`+`GSE236402` (111) | 0/139,416 splicing, 0 `HERV`, 0 `EBV`/`HHV-6A` | ~3-fold blood / d >= 3.09 plt |
| Long COVID PEM | Appelman 2024 (46) | `SDH` stain -0.80 SD; 1-wk plasma `FAICAR` q = 0.004 | Long COVID; 0/116 metab; step p = 0.14 |
| Immune re-tests | `Vu`/`NIH`/`Nova`/`GSE348931` | Naive-B nominal (q = 0.098); bulk T null vs 2.9x `PDCD1` | Memory-B untested; keys missing |
| CSF & astrocytes | `ST003178` (38), `ST004667` (42) | 0 endog. CSF FDR; `DHPG`–`MetSO` q = 0.049; 0/142 `COVID+` | N = 38 cross-sec; 24h in vitro |
| Controlled CPET | Cornell/NIH/Utah (`mapMECFS`) | 0/1,359 true-`PF4`/`PPBP` CPET hits (1 coh, ~0.6–0.7 SD power; `PC2` = plt); `ΔXanthine` vs S7 `VO2peak`; `MYBPC1` down 5/5 | S7 indirect; mean/steps null; own re-run |

## What holds up and limits

Credit Bouquet (blood null, a small number of low-coverage runs), Vu (single-gene null + platelet gene sets), Walitt (B-cell shift, null blood `PD-1+`/NK), and Appelman (`SDH` drop, 1-wk glycolytic shifts). Blood RNA cohorts (25 blood, 58 scRNA) detect only ~3-fold or 1.2–1.6 SD shifts, and these data do not localize PEM to tissue metabolism. In our own true-`PF4`/`PPBP` (`2697-7`/`4544-4`) + `PC1`/`PC2` re-run of Cornell 2-day CPET proteomics (1,359 validated proteins, one cohort of 108–124 people, not yet externally audited), 0 of 1,359 pass 5% BH-FDR for `Dx × Time` across four contrasts or for `Sex × Dx × Time` across three contrasts (smallest q = 0.177 under `TruePlt`, 0.376 under the PC model), with 80% first-hit power only for a group-by-time gap of ~0.6–0.7 SD for a typical protein (range 0.4–1.0 SD); delta-proteome `PC2` (16.5%–19.9% of variance) tracks true ex vivo platelet activation (`r = +0.912` on 24h changes, `dPF4`/`dPPBP` +0.426 SD, p = 0.023), while acute `MMP9` shows no detected difference between groups (-0.06 SD [-0.43, +0.30] on day 1; -0.18 [-0.53, +0.17] on day 2) and `ESM1`/`FLT1`/`TEK`/`ENG`/`NOTCH3` show no `Dx × Time` divergence. QC: sensitivity analyses for sample-metadata checks in `GSE251872` are reported both ways (individual sample flags omitted from public pages); in `GSE227375`, deposited GEO platform metadata appear to split male case and control libraries across `GPL18573` and `GPL21290`, leaving an open question about platform and batch confounding pending independent verification (credit Gamer's longitudinal design and NanoString validation; cross-sectional reuse here is restricted to single-platform `GPL21290` women). A second internal statistical check re-derived the Appelman workbook and checked the public whole-blood CPET series; the raw-FASTQ splicing/virome/five-study herpesvirus audit, immune scRNA-seq, CSF/astrocyte, true-platelet CPET proteomics re-run, and controlled-access sections were not externally re-run. Only Appelman 24h checks run via `--public-only`; full tables live in [DETAILS.md](DETAILS.md).

## Open questions / next checks

1. Once `GSE348931` releases its barcode keys, does `CD8+` checkpoint elevation separate Long COVID from controls?
2. Does overnight `ΔXanthine` predict Day-2 aerobic drop alongside individual work and diaries?
3. Do independent exercise cohorts replicate the 1-week plasma `FAICAR` rise and the CSF `DHPG`–methionine sulfoxide link?

## Reproduce

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python3 reproduce.py --public-only --cache-dir ./cache --out-dir ./results
OMP_NUM_THREADS=1 python3 reproduce.py --check all --mapmecfs-dir /path/to/authorized_dir
```

Public run ~10 s; full tables and controlled-access checks are in [DETAILS.md](DETAILS.md).
