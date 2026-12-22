# Striatal Medium Spiny Neuron Genetics, Regulatory Fine-Mapping, and Boundary Audit

> **Research use only — not clinical advice:** Exploratory research hypotheses only; not medical advice, diagnoses, or treatments.

**Verdict / Evidence strength:** **Exploratory brain localization — individual splicing, methylation, structural, and rare-variant leads remain unconfirmed.** Common risk is mostly non-coding (as for most traits), leans toward brain genes and medium spiny neurons as a class (Maccallini 2026), and shows no detectable sex difference; external replication of FM-null loci stays at chance.  
**Access:** Public summary stats and 20 tables in `data/` (0 individual rows; cardiac-adjusted `FKTN` needs controlled-access biobanks).  
**Sources:** [DecodeME](https://osf.io/rgqs3/), [Maccallini](https://doi.org/10.21203/rs.3.rs-9702020/v1), [Lee](https://doi.org/10.64898/2026.06.08.26355171), [Huang](https://doi.org/10.5281/zenodo.24772218), MVP, FinnGen, EstBB, AoU, SingleBrain, GTEx ([`DETAILS.md`](DETAILS.md)).

## Summary

We examined where inherited ME/CFS risk acts across brain cell types, gene switches, RNA splicing, immune cells, blood vessels, mitochondrial genes, and exercise traits across five biobanks. As for most traits, common risk sits mainly outside coding DNA, leans toward brain genes and striatal medium spiny neurons as a class, and is shared across sexes without a detectable difference. No inherited enrichment appears in immune cells, brainstem nuclei, blood–brain barrier cells, mitochondrial pathways, or UK Biobank and All of Us rare-burden scans. Individual splicing, methylation, imaging, and binding leads remain hypotheses needing non-UK replication and lab testing.

## Main findings

Under continuous conditional models, striatal medium spiny neurons rank first or second in UK DecodeME (first in 6/6 random 86% thinnings) with same-sign nominal support in US veterans (p = 0.011 all; 0.12 shared); AoU survey cases replicate the 31-class brain profile (r = +0.51, p = 0.0031), and brain open chromatin supports dual cortico-striatal regulation. Ranking is method-sensitive: eccentric spiny neurons rank third under decile coding (p = 0.003) and third (p = 0.079) after variant-level FM subtraction, UK and US cohorts do not match on fine subclusters (r = -0.07), and EIV assuming unit error variance (`κ = 1`) turns near-singular in 7-/8-trait fits (`SUPER7_TIRED` boot Z = 0.28, CI -2.67 to +5.57; `SUPER8` CI -0.67 to +3.20; 9-trait models lacked EIV).

Across five biobanks (26,871 EHR; 32,666 survey), two genome-wide significant loci show low FM overlap: `19q12` `TSHZ3` (survey 1.9e-8 vs. EHR 7.9e-6, AoU reversed) and `15q15.2` (`TUBGCP4`/`ZSCAN29`, survey 1.0e-8). `Borzoi` predicts `rs12610218` breaks a `RUNX1/2/3` motif at `TSHZ3` (matching lower `TSHZ3` in IN p = 0.0031 and MG 0.022), `rs6875678` perturbs a `WWC1` `CTCF` insulator, `rs2252259` marks a `CSE1L` promoter (Huang Dec 2026 sole gene FDR q = 0.0011; 0 novel Huang genes replicate outside UKB), and `rs6742187` alters a hormone-receptor motif at `UGP2` (`SuSiE n_cs = 0`). Mouse striatal `Bcl11b` cKO (`GSE185476`) lowers `Anks1b` and `Ugp2`, raises `Cse1l`, and leaves `Tshz3` null.

Twenty candidate splicing colocalizations at 16 mostly sub-threshold loci (1/16 below 5e-8 in DecodeME; 18 brain/muscle, 2 blood-only; 138 loci, 12 tissues, 422 tests; 3/20 survive subtraction; `H4_FM < 0.10` misses 0.3× sharing 71% of the time and does not bound per-locus FM/ME effect ratios) remain hypotheses. Across 116 loci, external EHR sign agreement is 21/29 (FM-associated) vs. 43/87 (FM-null, chance; survey 28/29 vs. 46/87): `ANKS1B` replicates in AoU EHR (z = +3.9, p = 8.8e-5) but not survey (z = +0.83, `META5_SURVEY` 2.3e-3, not GWS), `SHISA6` lacks external support (p = 0.56), and `SCN1A`, `UGP2` `rs6546029`, and `PRDX6` fail externally. Methylation scans find 24 lead-linked rows at 9 loci without causality (`UGP2` Hap B fails HEIDI; median GWAS p = 2e-5).

Outside HLA, inherited liability to autoimmune disease, blood-cell traits, hormones, blood pressure, and BMI shows at most modest average effects on ME/CFS across 68 testable exposures (of 73 examined); BMI and education differ from fibromyalgia (p = 4e-8 and 2e-7), and `FOXP4` differs from Long COVID (OR = 1.01 [0.94–1.09] vs. 1.3–1.6; fibromyalgia lacks it too). Among 40 tightly bounded null exposures converted to per-SD of liability, 33 exclude OR >= 1.15 and 38 exclude OR >= 1.25 per SD (95% CI definition; covering 9 classical autoimmune diseases plus IBD combined), yet removing HLA drops 38%–88% of autoimmune instrument information, non-HLA genetic correlations remain positive for SLE (+0.27), hypothyroidism (+0.16), and psoriasis (+0.14), and liability bounds do not exclude an effect of having the disease itself. For `EBV_ZEBRA` and `HHV6` antibodies, the signal lies entirely in HLA with no adequate non-HLA instruments (making non-HLA MR uninformative, and inherited antibody level is not infection). Unsplit FinnGen asthma passes multiple-testing correction (OR = 1.17, p = 3e-7; UKB 1.06, p = 0.036; post-hoc 11–14-locus subset does not differ from remaining loci), ME/CFS and Long COVID share genetic correlation (~+0.3 to +0.4) whose independence from fibromyalgia and depression cannot yet be determined (`51% ± 17%` of DecodeME covariance remains; striatal `eMSN` is not testable in current Long COVID GWAS), and sleep duration is genetically uncorrelated with ME/CFS (+0.04 ± 0.04) and negative with fibromyalgia (-0.16).

| Domain | Headline result | Statistical bound or caveat |
|---|---|---|
| Sex & rare exomes | Female–male `rg = 1.01` (CI 0.74–1.28; 47/58 leads); 0 exome hits | `rg = 0.8` open; 504,840 EHR / 329,920 survey `pLoF < OR 5–6` open; 0 `chrX` hits |
| `FKTN` & `Boltz-2` | Suggestive rare `pLoF` (het p = 0.11 vs. `c.1167dup`, Walker–Warburg) | 0/5 matriglycan; 3-seed 3D model predicts active-site binding for `citicoline`, `FAD`/`FMN`, distal `uridine`, weak binding for `D-ribitol` |
| `chr6` MHC & `OneK1K` | ~0.6% `h²` in MHC (1 CS `H4C8`); `C4` <= 1.08; 0 `OneK1K` FDR | `HLA-C*03:03` unreplicated; `DQB1*03:03` excluded at 1.5 in DecodeME (UB 1.09); half-neuronal immune effect open |
| Brainstem, BBB, Mito, Exercise | 0 FDR across 9 brainstem/DRG atlases, BBB, `MitoCarta`, 132+13 MR | `GDF15` OR 0.86–1.19 open; 0/7 biobanks have `chrM`; activity MR uninformative (`OR ~4.2`/SD) |
| Non-HLA risk-factor MR (68/73) | 33/40 <= OR 1.15 & 38/40 <= 1.25/SD; BMI/EA4 vs. FM; `FOXP4` vs. LC | Non-HLA liability only (38%–88% HLA info lost); disease state open; `EBV`/`HHV6` uninformative |

## What holds up and limits

Credit belongs to DecodeME (2025), Maccallini (May 2026), Lee (June 2026), and Huang (Dec 2026). Linear removal of FM, MDD, and UKB education (Loh 2018, `GCST90029013`, sharing DecodeME controls) adds 32%–40% comparator noise and places migraine overlap (residual `rg = -0.03 ± 0.07`; non-UK ME-to-migraine suggestive q = 0.0001–0.03) in the shared part (`NOTCH3` uninformative; `SH3PXD2A` decoupled from `NT5C2`). Four loci share UKB BIG40 MRI variants (one on residual), but height loci overlap MRI traits at p < 1.2e-4 just as often (12.6 vs. 9.7 per locus, 1.7 random). Liu & Guedj (*EBioMedicine*, 2026) found lower striatal `(+)[11C]DTBZ` VMAT2 PET (dopamine-releasing terminals, not MSNs) in 24 long-COVID vs. 24 controls, with five confounds (100% depression, 0 MDD controls; unselected controls 1.706 cut gap 29%; interim 24/45; rasagiline patent COI; no PVC). Sleep MR (`1.58`, one subgroup, corrected p = 0.13) fails outside UKB (without differing significantly from non-UKB), half of candidates were untested in Perturb-seq, patient-only CSF cAMP–EEfRT is null, `GPR22` is cardiac-blocked, `PDE1B` lacks genetic replication, and `FKTN` cardiac adjustment needs controlled-access data. Independent review checked the headline brain-cell, sex, and non-HLA boundary claims against summary statistics and aggregate tables; colocalizations, MAGMA gene-set runs, `Borzoi`, and `Boltz-2` models were not externally re-run.

## Open questions and next checks

1. Do `ANKS1B`, `TSHZ3`, and splicing leads replicate in larger non-UK EHR and symptom cohorts?
2. Does `FKTN` persist in controlled-access UKB/AoU data after heart-failure adjustment?
3. Does CRISPR perturbation of `rs12610218` or `rs6742187` shift `TSHZ3` or `UGP2` RNA in human cells?

## Reproduce

Runs 9 checks on `data/` in <2 s (zero downloads). Extended tables: [`DETAILS.md`](DETAILS.md).

```bash
pip install -r requirements.txt && OMP_NUM_THREADS=1 python3 reproduce.py
```
