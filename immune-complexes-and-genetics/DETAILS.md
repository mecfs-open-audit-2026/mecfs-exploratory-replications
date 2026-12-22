# Technical Details: Antibody-Bound Plasma Proteins, HLA/MHC Audits, Rare-Variant WES, Sleep Variability, and `KMO` CSF Chemistry

> **Research use only — not clinical advice.** Companion technical appendix to [`README.md`](README.md). All checks run strictly on public repositories and public summary statistics.

## 1. Public Upstream Data Sources

- **`cic` (`PXD065439`):** Liu et al., *Brain Behav Immun Health* (2026), DOI [`10.1016/j.bbih.2026.101187`](https://doi.org/10.1016/j.bbih.2026.101187) (PRIDE [`PXD065439`](https://www.ebi.ac.uk/pride/archive/projects/PXD065439): `summary.txt`, `proteinGroups.txt`). Material is Protein G-captured IgG and co-purified proteins.
- **Independent chronic PASC plasma DIA pointer (`MSV000098368`):** Beimers et al., *Scientific Reports* (Oct 2026), MassIVE `MSV000098368` (`N = 199`: 155 chronic PASC patients vs. 44 controls; see also [`../complement-c4d-cleavage-cic/`](../complement-c4d-cleavage-cic/)).
- **`hla`:** All of Us HLA PheWAS additive summary statistics zip (`NS_326.1` MS, `SS_807.1` CFS, `MS_700.11` SLE); FinnGen R13 `G6_POSTVIRFAT` (314 cases / 460,581 controls). Cross-referenced with DecodeME (Boutin et al. 2025) and Maccallini (*Research Square*, 15 May 2026, `doi:10.21203/rs.3.rs-9702020/v1`).
- **`wes`:** Genebass UK Biobank 394,841 WES gene-burden parquets (`CFS_20002_1482`, `G93_Brain_PVFS`; `missense|LC`, `pLoF|missense|LC`, `pLoF`, `synonymous`), paired with independent replication in US Veterans MVP (`GCST90479178`, 3,891 cases) and FinnGen R13 (`G6_POSTVIRFAT`, 314 cases).
- **`sleep-sd`:** Public aligned HapMap3 summary statistics for [DecodeME](https://osf.io/rgqs3/), fibromyalgia ([GCST90838615](https://www.ebi.ac.uk/gwas/studies/GCST90838615)), [Jones et al. 2019](https://doi.org/10.1038/s41467-019-09576-1) UKB wrist sleep duration/SD, shift work, and 1000G EUR `l2.M_5_50` weights.
- **`kmo-csf`:** Public harmonized GWAS summary statistics from [Wang et al. 2024](https://doi.org/10.1038/s41588-024-01973-7), [Reus et al. 2025](https://doi.org/10.1038/s41380-025-02934-0), [CLSA 2023](https://doi.org/10.1038/s41588-022-01270-1), [GTEx v10 API](https://gtexportal.org/home/datasets/), and [DecodeME](https://osf.io/rgqs3/).

## 2. Sub-Check Technical Breakdown

### 2.1 Antibody-Captured Proteomics (`cic`, `PXD065439`) & PASC DIA Pointer (`MSV000098368`)

- **Source-paper attribution:** This is our re-analysis of Liu et al. (2026, `PXD065439`). The published paper reported lower `FCN2` and named neither `FCN3` nor `IGLV2-11`.
- **Batch quarantine & sensitivity notes:**
  - Quarantined batches: `1380` (a small ME-only batch) and `1493` (11 MS-Control-only samples) are completely confounded by diagnosis and excluded from healthy-control comparisons.
  - Scripted retained batches: `reproduce.py` retains all four balanced batches (`1336`, `1367`, `1480`, and `1481`; 783 raw -> 685 clean protein groups) using HC3 standard errors with finite-sample t-reference inference (`use_t=True`).
  - **Batch `1480` sensitivity note:** Balanced batch `1480` (5 patients, 6 controls) was excluded in an earlier 3-batch run (195 ME, 175 PCSCFS, 199 pooled proteins); adding batch `1480` shifts classic ME/CFS `FCN3` FDR from `0.0855` to `0.29`.
  - **Inference reference sensitivity:** Switching from a normal approximation to finite-sample t-reference inference (`use_t=True`, now the default in `reproduce.py`) shifts post-COVID `FCN3` from `p = 4e-5` to `5e-4`, and `IGLV2-11` from `p = 3e-9` to `9e-7`.
- **Reproduced `PXD065439` protein statistics:**
  - **`FCN3` (`O75636-2`):** The headline figure (`FDR = 0.00254`, `lfc = +1.058`, `p = 4.18e-5` normal / `5e-4` with `use_t=True`) belongs to post-COVID ME/CFS (`PCSCFS`, batch `1481`, 23 people) vs. HC and **cannot be separated from LC-MS run order** (`+0.40, 95% CI -1.81 to +2.61`). Classic ME vs. HC is nominal (`lfc = +0.788`, `p = 0.00172`, `FDR = 0.0855` without batch `1480`, `0.29` with batch `1480`; IgG-normalized `lfc = +1.056`, `FDR = 0.0219`). Pooled ME + PCSCFS vs. HC `lfc = +0.899`, `FDR = 0.00831` (IgG-normalized `lfc = +1.310`, `FDR = 1.02e-4`).
  - **`IGLV2-11` (`P01706`):** Classic ME vs. HC is **null** (`lfc = +0.203, p = 0.407, FDR = 0.817`). The numerically strongest post-COVID signal in batch `1481` reproduces (`lfc = +1.654, p = 2.92e-9` normal / `9e-7` with `use_t=True`, `FDR = 5.11e-7`, weakening after run-order adjustment to `+1.10 [+0.21, +1.99], p = 0.015, FDR = 0.14`, with no drift within controls).
  - **Other pooled IgG-normalized hits:** `C4A` (`FDR = 3.66e-4`), `C3` (`FDR = 0.0236`), `C8B` (`FDR = 0.0236`), `IGHV3-13` (`FDR = 0.0246`).
- **Independent chronic PASC plasma DIA pointer (`MSV000098368`, Beimers et al., *Sci Rep* Oct 2026):** In batch-randomized plasma DIA mass spectrometry (`N = 199`: 155 PASC vs. 44 controls), `FCN3` is elevated (`M2 +1.409, p = 0.0007, panel q = 0.0076`; `M3 +1.289, p = 0.0025`). It reaches `p < 0.05` in two patient subsets (`PASC_first n = 103: +1.434, p = 0.0014`; `PASC_second n = 52: +1.230, p = 0.046`) compared against **one shared 44-person control group**, and is flat in recovered COVID vs. healthy controls (`p = 0.99`).

### 2.2 Classical HLA (`hla`) & Chromosome 6 MHC / `C4` Bounds

- **All of Us HLA PheWAS (`META3`, Bonferroni `1.52e-4` across 330 alleles):** MS (2,086 cases / 224,773 controls) yields 24 Bonferroni-significant alleles vs. 0 for CFS (4,364 cases / 218,442 controls; top CFS allele `H.01.04`, `OR = 1.42, p = 0.00317`). `HLA-DRB1*15:01` shows `OR = 2.70` (`p = 9.76e-154`) in MS vs. `OR = 1.06 [0.99–1.13]` (`p = 0.0736`) in CFS (the large cross-trait difference reflects the known MS effect, not an ME/CFS signal: a null trait with `OR = 1.00` and the same precision gives `p ~ 1e-88`; EUR, AFR, and AMR all show the MS association without a detectable CFS association).
- **FinnGen R13 `G6_POSTVIRFAT`:** 314 cases / 460,581 controls (wide standard errors); `rs9462027` (`G->A`) `beta = -0.1865, SE = 0.0895, p = 0.0371`.
- **Calibrated `chr6` MHC & `C4` summary (full analysis in [`../striatal-eccentric-msn-genetics/`](../striatal-eccentric-msn-genetics/) and [`../neuronal-heritability-and-eqtls/`](../neuronal-heritability-and-eqtls/)):**
  - Roughly `0.6%` (`0.3%–1.0%`) of common-variant ME/CFS heritability sits in the `25–35 Mb` MHC window; subtype differences are not detectable.
  - One credible set is resolvable in the 489-person 1000G EUR LD panel (`6p22.2 H4C8`, pleiotropic).
  - No complement `C4A`/`C4B` effect exceeds `OR 1.08`, and sex differences are not testable at available power.
  - `HLA-C*03:03` is the top allele of one scan (`q = 0.16` across 664 tests, unreplicated); `DQB1*03:03` (Lande 2020, published OR 1.5) is excluded at its published effect size in DecodeME (`OR = 1.038`, upper limit `1.09`), while smaller effects or ancestry/ascertainment differences remain open; `0/37` viral-specific colocalizations pass.

### 2.3 Rare-Variant Exome Burden (`wes`, UKB Genebass & Non-UKB Non-Replication)

| Phenotype & mask | Tested genes (`λ_GC`) | `AFG3L2` result | Other / comparator genes |
|---|---|---|---|
| UKB `CFS_20002_1482`, `missense|LC` | 19,030 (`λ_GC = 0.843`) | SKAT-O `p = 6.928e-7` (Burden `p = 1.138e-6, beta = +0.0374`) | `ETFDH p = 2.875e-2` |
| UKB `CFS_20002_1482`, `pLoF|missense|LC` | 18,259 (`λ_GC = 0.833`) | `p = 1.250e-6` | `ETFDH p = 5.755e-4` |
| UKB `CFS_20002_1482`, `pLoF` | — | `p = 1.000` | `PDK1 p = 1.255e-4`, `HPDL p = 2.599e-4`, `ETFDH p = 4.019e-3` |
| UKB `synonymous` calibration | — | `p = 0.090` | `ETFDH p = 0.446` |
| UKB `G93_Brain_PVFS` (ICD-10) | — | `p = 0.073` | `ETFDH p = 0.931` |
| **Non-UKB replication (`rs117182113`, `p.Leu772Phe`)** | US MVP (3,891 cases) + FinnGen R13 (314 cases) | **Combined `OR = 0.952 [0.647–1.400]`, one-sided `p = 0.599`** | MVP `OR = 0.968 [0.650–1.441]`; FinnGen `OR = 0.720 [0.144–3.598]` (winner's curse; see [`../neuronal-heritability-and-eqtls/`](../neuronal-heritability-and-eqtls/)) |

### 2.4 Sleep-Timing Variability Genetic Slopes (`sleep-sd`)

200-block jackknife LDSC across 953,356 HapMap3 SNPs (post-hoc secondary comparison of genetic slopes in minutes per SD of inherited liability; no patient's sleep was directly compared; 5-trait vs. 12-trait covariance differs by ~0.05–0.10 min):
- `r_g(DecodeME, Fibromyalgia) = +0.743 [+0.677, +0.810]` (`p = 1.85e-106`).
- **DecodeME:** mean sleep duration `+2.04 min [+0.26, +3.82]` (`r_g = +0.111, p = 0.0244`), nightly SD `-0.14 min [-1.25, +0.97]` (`p = 0.801`).
- **Fibromyalgia:** mean sleep duration `+0.24 min [-1.24, +1.72]` (`p = 0.754`), nightly SD `+2.17 min [+1.28, +3.06]` (`r_g = +0.423, p = 1.99e-6`).
- **Shift-work calibration:** nightly SD `+1.38 min [+0.11, +2.66]`.
- **Excess nightly SD slope (FM − DecodeME):** `+2.31 min [+1.09, +3.53]`, `p = 1.99e-4`. Participation and education genetics confound sleep-variability summary statistics.

### 2.5 CSF vs. Blood `KMO` Locus Separation (`kmo-csf`)

As reported by Wang et al. (2024) for CSF kynurenine and extended here to CSF quinolinate (one-signal colocalization across 500 kb, `MAF >= 0.03`):
- **`rs12079041-A` (CSF/nerve locus):** CSF kynurenine `+0.067` (`p = 1.32e-24`, Wang) and `+0.332` (`p = 8.11e-6`, Reus), CSF quinolinate `-0.168` (`p = 1.08e-13`), CSF kynurenate `+0.051` (`p = 0.00168`); CLSA plasma kynurenine `+0.039` (`p = 0.16`) and quinolinate `-0.033` (`p = 0.219`); GTEx v10 `Nerve_Tibial` `KMO` (`NES = +1.23, p = 4.7e-54`).
- **`rs61825638-T` (blood/spleen locus):** CLSA plasma kynurenate `+0.336` (`p = 1.41e-85`); GTEx v10 `Whole_Blood` (`NES = -0.17, p = 7.3e-7`), `Spleen` (`NES = -0.28, p = 1e-6`).
- **Colocalization prior sensitivity:** CSF quinolinate vs. Reus CSF kynurenine (2,632 SNPs): `H4 = 0.983` (`scale = 0.15, p12 = 1e-5`, opposing mass `1.000`), dropping to `H4 = 0.533` (`scale = 0.05, p12 = 1e-5`) and `H4 = 0.103` (`scale = 0.05, p12 = 1e-6`). CSF vs. CLSA plasma quinolinate (2,916 SNPs): `H3 = 0.990–1.000`, `H4 = 0.000–0.004`. Tightly linked variants (`rs12079041` vs. `rs12083705`, 157 bp apart) are not separable.
- **DecodeME single-variant lookups (not MR):** `rs12079041-C` `OR = 1.0019 [0.9584, 1.0474]` (`p = 0.932`); `rs61825638-T` `OR = 0.9975 [0.9692, 1.0267]` (`p = 0.866`). These weaken large lifelong additive risk effects of these two alleles, not acquired or post-exertional CSF metabolic changes.
