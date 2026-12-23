# Antibody-Bound Plasma Proteins, HLA, Rare Exome, Sleep Variability, and `KMO` Chemistry

> **Research use only — not clinical advice:** Exploratory re-analyses on public datasets; none establishes a biomarker, diagnosis, or treatment.

**Status:** **Null check** | **Kind of evidence:** Public IgG pull-down proteomics, All of Us HLA, rare-variant exome, sleep-genetics, and kynurenine-pathway summary lookups | **Sample sizes on this page:** PXD065439 IgG pull-downs, Beimers proteomics, All of Us, FinnGen, Genebass, and DecodeME summary statistics | **Seen in a second dataset in this repository:** Yes (for HLA, AFG3L2 rare-exome, and KMO genetic nulls across biobanks; no for exploratory FCN3)  
**Verdict summary (Null check):** `AFG3L2` exome non-replication and null `HLA-DRB1*15:01` / `KMO` single-variant lookups hold; `FCN3` proteomics and sleep slopes are exploratory.
**Access:** Public repositories and summary statistics only (zero controlled-access data).  
**Sources:** Liu (2026, `PXD065439`, doi:10.1016/j.bbih.2026.101187), Beimers (2026, `MSV000098368`), AoU, FinnGen, Genebass, Jones (2019), Wang (2024), Reus (2025), CLSA, DecodeME ([`DETAILS.md`](DETAILS.md)).

## Summary

Five public datasets were audited to test whether antibody-bound plasma proteins, classical HLA variants, rare `AFG3L2` variants, inherited sleep-timing variability, or spinal-fluid kynurenine genetics distinguish ME/CFS. After quarantining confounded batches, ficolin-3 (`FCN3`) trends higher in antibody pull-downs and rises in an independent long-COVID plasma study, whereas `AFG3L2` fails outside UK Biobank, `HLA-DRB1*15:01` shows no detectable ME/CFS risk, and two `KMO` variants are null. Run-order confounding, shared controls, and modest case counts leave small effects open.

## Main findings

Our re-analysis of Liu et al. (2026, `PXD065439`) examines Protein G-captured IgG pull-downs; the paper reported lower `FCN2` and named neither `FCN3` nor `IGLV2-11`. Confounded batches 1380 (a small ME-only batch) and 1493 (11 MS-only) are excluded, while `reproduce.py` retains balanced batches 1336, 1367, 1480, and 1481 using finite-sample t-reference inference (`use_t=True`). The headline figure (`FCN3`, `O75636-2`, false-discovery rate [FDR] = 0.0025; p = 5e-4 with `use_t=True`) belongs to post-COVID ME/CFS in batch 1481 (23 samples) and cannot be separated from run order (+0.40, CI -1.81 to +2.61), whereas classic ME/CFS `FCN3` is nominal without batch 1480 (FDR 0.086; 0.29 with batch 1480). The numerically strongest post-COVID signal (`IGLV2-11`) reproduces in batch 1481 (+1.10, CI +0.21 to +1.99, p = 0.015, FDR 0.14 with run order; no drift in controls) while remaining null in classic ME/CFS (p = 0.41). Independently, batch-randomized chronic long-COVID plasma DIA (`MSV000098368`, Beimers 2026, 155 vs. 44) finds higher `FCN3` (p = 0.0007, q = 0.0076) across two subsets (n = 103, 52) sharing one 44-person control group, flat in recovered COVID (p = 0.99; [`../complement-c4d-cleavage-cic/`](../complement-c4d-cleavage-cic/)).

In All of Us HLA data, `HLA-DRB1*15:01` is not detectably associated with ME/CFS (OR = 1.06, CI 0.99–1.13, p = 0.074) vs. OR = 2.70 in MS (24 Bonferroni alleles in MS vs. 0 in CFS). Across chr6 ([`../striatal-eccentric-msn-genetics/`](../striatal-eccentric-msn-genetics/)), ~0.6% (0.3%–1.0%) of ME/CFS heritability sits in the MHC, one credible set resolves in a 489-person LD panel (`H4C8`), no `C4` effect exceeds OR 1.08, `HLA-C*03:03` is unreplicated, `DQB1*03:03` (Lande 2020, published OR 1.5) is excluded at its published effect in DecodeME (upper limit 1.09; smaller or ancestry-specific effects open), and 0/37 viral colocs pass.

UKB `AFG3L2` fails outside UKB (US veterans + FinnGen R13, [`../neuronal-heritability-and-eqtls/`](../neuronal-heritability-and-eqtls/)), sleep variability contrasts two genetic slopes rather than patient sleep, and `KMO` extends Wang (2024)'s CSF-vs.-blood split to quinolinate with null single-variant DecodeME lookups (not MR).

| Check | Key result | Calibration & verdict |
|---|---|---|
| `cic` | ME `FCN3` FDR 0.086 (0.29 w/ b1480); PASC DIA q = 0.0076 | Exploratory: b1481 run-order confounded; shared 44 controls |
| `hla` + `chr6` | `DRB1*15:01` OR 1.06 (MS 2.70); MHC ~0.6% `h²`; `C4` <= 1.08 | No MS-like HLA signal; subtype & small effects open |
| `wes` | UKB `AFG3L2` 6.93e-7; non-UKB `p.Leu772Phe` OR 0.95 (0.65–1.40, p = 0.60) | Not replicated outside UKB; winner's curse |
| `sleep-sd` | FM +2.17 vs. DecodeME -0.14 min/SD (+2.31, CI 1.09–3.53, p = 2.0e-4) | Post-hoc genetic slope contrast, not patient sleep |
| `kmo-csf` | CSF vs. blood `H3 = 0.99–1.00`; DecodeME OR 1.002 / 0.998 | Split replicates (prior-sensitive); single-SNP lookup null |

## What holds up and limits

Credit belongs to Liu (2026), Beimers (2026), Wang (2024), DecodeME (2025), and Maccallini (15 May 2026, doi:10.21203/rs.3.rs-9702020/v1). Batch 1480, `use_t=True`, and run order attenuate `PXD065439`; `MSV000098368` shares 44 controls; FinnGen `G6_POSTVIRFAT` has 314 cases; sleep slopes use summary stats; `KMO` checks two SNPs, not MR. A second internal statistical check re-derived `PXD065439` (`FCN3`/`IGLV2-11`), HLA, `AFG3L2`, sleep-SD slopes, and `KMO` lookups from public tables; `MSV000098368` DIA and chromosome 6 colocalizations were not externally re-run.

## Open questions and next checks

1. Does plasma or IgG-bound `FCN3` replicate in a blinded, batch-balanced ME/CFS, long-COVID, MS, and control study?
2. Can non-UKB exomes clarify whether any rare burden exists in `AFG3L2`?
3. Do actigraphy studies match the ME/CFS vs. FM sleep-variability contrast?

## Reproduce

Runs on local downloads; full flags, batch sensitivities, and prior ladders: [`DETAILS.md`](DETAILS.md).

```bash
python reproduce.py --check all --cic-dir /path/to/PXD065439 ...  # or --check cic|hla|wes|sleep-sd|kmo-csf
```
