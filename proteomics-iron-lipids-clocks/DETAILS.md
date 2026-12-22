# Technical Details: Resting Serum/Plasma Proteomics, Female Iron Status, Endocrine Genetics, Lipids, and Clocks

> **Research use only — not clinical advice:** All analyses documented here are strictly observational and hypothesis-generating for research and future study design.

This document preserves corrected multi-cohort proteomics estimates, UK Biobank out-of-sample replication, Zurich 6-month Long COVID benchmarks, pooled iron/menopause checks, Mendelian randomization (`MR`) tables with explicit units and confidence intervals, clinical chemistry, step-severity notes, lipids, and aging clocks supporting [README.md](README.md).

---

## 1. Platelet-Probe Correction, Serum vs Plasma Split, and Four-Cohort ME/CFS Proteomics

**Important technical disclosure:** Ten earlier exploratory analysis scripts mislabelled SomaScan probes `2785-15` (CCL8) and `4152-58` (KLKB1) as platelet markers PF4 and `PPBP` instead of the real probes `2697-7` (PF4) and `4544-4` (`PPBP`). The UK Olink Long COVID analysis (Zenodo 14772494) and `reproduce.py` used the real platelet probes, whereas the four-cohort exploratory vascular, sex-interaction, 2-day CPET, and step-severity scripts used the mislabelled pair. Below, **all four-cohort ME/CFS vascular and MMP9 values are the corrected estimates using real PF4 (`2697-7`) and `PPBP` (`4544-4`)**; un-rerun exploratory `r_plt_HC` and "non-platelet" claims have been removed.

**Sample matrix disclosure:** Two of the four ME/CFS cohorts are **serum** (`Bergen`, Hoel et al. 2026, N = 79; `NIH`, Walitt et al. 2024 SST tubes, N = 33), and only two ME/CFS cohorts (`Cornell`, N = 128; `Columbia`, N = 70) plus `UK Olink 3072` (N = 101) are **plasma**. No duplicate genetic fingerprints (r > 0.70) appear across the four ME/CFS cohorts (N = 309–310; CycloME N = 35 is a Bergen subset and excluded; `PAD000026` equals `hoel_mmc2.xlsx`; Cornell SomaScan is pre-log2). NIH, Cornell, and Columbia originally reported no single protein passing correction in overall resting comparisons (Columbia Table S6A listed lower hepcidin at uncorrected p = 0.033 and MMP9 p = 0.86); **Bergen (Hoel et al.) is the discovery cohort** that first reported a broad reduction of neutrophil proteins including MMP9.

### Corrected Four-Cohort ME/CFS Estimates (Age + Sex + BMI + GlobalMed + Real PF4/`PPBP` + Haemoglobin)

| Protein | Age+Sex FE | Corrected FE [95% CI] (p) | Corrected RE p (I²) | Proteome-wide q (7,288 probes) / 49-gene q | Without Bergen (p) |
|---|---|---|---|---|---|
| MMP9 | -0.466 [-0.683, -0.248] | -0.457 [-0.675, -0.238] | RE -0.424 [-0.808, -0.040] (I² 66%) | FE 0.004–0.009 / RE 0.64–0.96 | -0.28 [-0.54, -0.03] |
| NOTCH3 | -0.35 | -0.387 [-0.599, -0.174] (0.0004) | 0.005 (I² 33%) | 0.054 / 0.009 (49-gene) | -0.29 (0.015) |
| HSPG2 (3 cohorts) | -0.33 | -0.413 [-0.628, -0.198] (0.0002) | 0.10 (I² 81%) | 0.036 / 0.0017 (49-gene) | -0.26 (0.03) |
| CDH5 | -0.30 | -0.352 [-0.587, -0.118] (0.003) | 0.10 (I² 76%) | 0.17 / 0.0017 (49-gene) | -0.16 (0.23) |
| NRP1 | -0.28 | -0.236 [-0.467, -0.006] (0.044) | 0.06 (I² 15%) | 0.46 / 0.009 (49-gene) | -0.14 (0.28) |
| `VWF` *(not established)* | -0.21 | -0.215 [-0.445, +0.016] (0.07) | 0.07 (I² 0%) | 0.51 / 0.017 (+LC) | -0.19 (0.14) |
| ANGPT2 *(not established)* | -0.31 | -0.101 [-0.262, +0.060] (0.22) | 0.14 (I² 66%) | 0.71 / 0.0017 (+LC) | -0.06 (0.47) |

*Selection denominator:* Vascular targets came from a 62-gene angiogenesis list (74 probes audited, 56 genes tested, 49 in the panel q-value family). Under real platelet probes, HSPG2 attenuates 46% on LAMA2 alone (-0.222, p = 0.039) and 63% on `NRP1 + CDH5 + VWF + LAMA2` (-0.153 [-0.345, +0.039], p = 0.12), overlapping with LAMA2 and vascular proteins without directly measuring tissue shedding. Mean correlation among the six vascular proteins is 0.08 in Cornell and 0.21–0.32 elsewhere; MMP9 correlates weakly or not at all with their mean depending on cohort (Bergen -0.29 [-0.50, -0.05], Cornell -0.05, Columbia +0.03, NIH -0.33 [-0.63, +0.06], UK Olink -0.10).

- **Neutrophil granule panel in all four ME/CFS cohorts:** Ten granule proteins (`MPO`, PRTN3, AZU1, `CTSG`, `LTF`, LCN2, MMP8, PGLYRP1, S100A12, `BPI`) ARE measured in all four ME/CFS cohorts and average lower together (ten-protein mean -0.42 [-0.64, -0.20], RE p = 0.08, I² = 76%; -0.17 [-0.43, +0.09] without Bergen; individual shifts: S100A12 -0.44, `BPI` -0.43, PGLYRP1 -0.37, `CTSG` -0.37, PRTN3 -0.33, `LTF` -0.33, `MPO` -0.26). Given the ten-protein mean, MMP9 shrinks to -0.15 [-0.31, 0.00], so MMP9 moves with other granule proteins rather than forming a separate axis. By matrix (age and sex), MMP9 is -0.68 in the two serum cohorts (Bergen -0.93 [-1.35, -0.51]; NIH -0.14 [-0.76, +0.48]) vs -0.32 [-0.61, -0.03] in the two plasma cohorts (Cornell -0.45 [-0.81, -0.10]; Columbia -0.06 [-0.55, +0.43]). Blood handling (clotting, tube type, shipping) remains untested as a cause. A contrary 2026 ELISA study (`PMC13278969`, 18 vs 18, using purchased control sera) reported **higher** serum MMP9 in ME/CFS. Clinical CBC neutrophil counts show no detected difference (NIH +0.02 ± 0.69 SD; Utah +0.31 SD, p = 0.097), blood/PBMC mRNA shows no detected difference (`GSE128078` p = 0.81; Vu 2023 p = 0.38–0.40), and Day-1 CPET acute MMP9 change shows no detected difference (`DiD` p = 0.69–0.78).

---

## 2. Out-of-Sample UK Biobank Plasma Test & Long COVID Comparators (Zurich & `MSV000098368`)

### 2A. Pre-Specified Out-of-Sample Test in UK Biobank Plasma (`Beentjes et al. 2025`, `PMC12254397`)
Group-level Olink estimates from Dataset EV6 (`Proteomics_TE`, age- and sex-adjusted; 169 ME/CFS cases vs ~13,500 controls; no individual-level UK Biobank data used):
- **MMP9 does NOT replicate lower:** **+0.085 SD (-0.066 to +0.237)**, one-sided p for lower = 0.865 (excluding -0.28, the four-cohort estimate without Bergen). Granule-protein mean in UK Biobank is +0.02.
- **NOTCH3 DOES replicate lower:** **-0.273 SD (-0.425 to -0.122)**, one-sided p = 0.0002 (passing the pre-set 0.0167 mark; women alone -0.16, p = 0.039). **Important limits:** single cohort, and cases had to report poor or fair general health while controls reported good or excellent health (in the same paper's clinical blood traits, dropping that rule shrinks effects to ~0.46×; not published for proteins, so specificity to ME/CFS vs poor health is not established).
- **`HAMP` (hepcidin):** Not on the UK Biobank Olink panel. In Germain 2021 (20 vs 20 women, possible overlap with Cornell), hepcidin points in the opposite direction (+0.3 to +0.5 SD, n.s.). Thus lower female hepcidin remains unreplicated outside the four discovery cohorts.

### 2B. All Seven Proteins in Zurich 6-Month Long COVID (`Cervia-Hasler et al., Science 2024`; N = 113, full real-platelet model n = 37/68)
- MMP9: base +0.02 (p = 0.92), full -0.02 (p = 0.921)
- NRP1: base -0.08 (p = 0.74), full -0.09 (p = 0.690)
- NOTCH3: base -0.30 (p = 0.15), full -0.23 (p = 0.241)
- HSPG2: base -0.44 (p = 0.05), full -0.43 (p = 0.047)
- CDH5: base -0.24 (p = 0.27), full -0.18 (p = 0.411)
- ANGPT2: base -0.30 (p = 0.16), full -0.25 (p = 0.201)
- **`VWF`: base +0.41 (p = 0.05), full +0.40 (p = 0.052)** — *higher* in Zurich Long COVID (plus Zurich female `HAMP` +0.61, p = 0.058, n = 20/31; male `HAMP` -0.75, p = 0.012, n = 17/37; male `FTL`/`FTH1|FTL` -0.77, p = 0.009–0.010).

### 2C. Chronic PASC DIA LC-MS/MS Sign Divergence (`MSV000098368`, Beimers et al. 2026)
Comparing two PASC waves (PASC_first n = 103, PASC_second n = 52) against the **same 44 noPASC controls** (27 Healthy + 17 `Acute_fu`, 10 randomized plates, M2 covariates): FCN3 (+1.409, q_panel29 = 0.0076; `PASC_second` p = 0.046), `C4B` (+0.606, q = 0.0076; opposite to Acute COVID -0.464), NOTCH3 (+0.268, q = 0.0076; `PASC_second` p = 0.050), NRP1 (+0.307, q = 0.0076; `PASC_second` p = 0.044), and HSPG2 (+0.250, q = 0.024) all move **UP** — opposite to chronic ME/CFS SomaScan — while `TF` (-0.255) and `HP` (-0.337) move down, `FTL` (`Sex × Dx` p = 0.013) and `HAMP` (`Sex × Dx` p = 0.056) replicate sex divergence, MMP9 (+0.152, p = 0.338) and CDH5 (+0.072) are null, and **0 of 1,729 LipiDex2 plasma lipids** pass 5% within-lipidome FDR (min q = 0.191 under M2; min q = 0.072 unadjusted within-lipidome vs 696/1,729 in Acute COVID).

---

## 3. Pooled Female Hepcidin / Iron Status Audit (No Per-Cohort Part-3 Tables; Zero < 5 Cells)

*Privacy and scope note:* Per-cohort breakdowns from the secondary clinical-confound audit are held back here and every group with fewer than five participants (including small non-anaemic premenopausal subsets and rare-variant carrier counts under five) is omitted; pooled estimates only are reported. Note also that 19 iron/reproductive probes × 10 strata × 4 models were inspected across exploratory tables.

- **Aptamer validation:** SomaScan `HAMP` (`3504-58`) is backed by its rare `deCODE` cis-pQTL (`rs185716928`), 8 iron trans-pQTLs, and paired NIH clinical ferritin (rho = +0.689, +0.784 in women). `FTH1|FTL` (`5934-1`) tracks clinical ferritin (rho = +0.967), and `TFRC_ECD` (r = 0.789) and `EPO` (r = 0.548) match Olink in `ProteinBridge`. TMPRSS6 (`11239-49`) cross-reacts with `VTN` and is excluded.
- **Primary pooled result — all women first:** Across all four ME/CFS cohorts, female `HAMP` averages **-0.52 SD (-0.79 to -0.26, I² = 0%, leave-one-out -0.44 to -0.60, proteome-wide q = 0.02 across 7,288 probes in women)**. Female ferritin is weaker (RE -0.35 [-0.82, +0.12], I² = 65%, without Columbia -0.16), and **NIH laboratory ferritin in women shows no detected difference (+0.02 SD [-0.83, +0.88], 9 vs 10)**. In men (47 vs 40), `FTH1|FTL` is higher (+0.61 [+0.19, +1.04]) and NIH laboratory ferritin is higher (+1.545 SD, p = 0.0020, 7 vs 10, median 182.0 vs 60.5 µg/L), while male `HAMP` (+0.22 [-0.13, +0.56]) is not established (`Dx × Sex_Female` hepcidin -0.71 [-1.13, -0.29]).
- **Menopause stratification (suggestive — requires measured menopausal status):** Pooled female `HAMP` is -0.74 SD (p = 0.0014, I² = 0%) before age 45, -0.79 (p = 0.016) at ages 45 to 54 (`FTL` -1.27, `FTH1|FTL` -1.23, `TFRC` +0.71), and -0.43 (p = 0.078) at age 55 or older (>=50 across 3 cohorts: -0.61 [-1.12, -0.10]). Direct age-bin interaction tests (>=55 vs <45) are **not significant** (`HAMP` p = 0.16, `FTL` 0.41, `FTH1|FTL` 0.37, `TFRC` 0.55). Under biochemical `FSH` grouping (note: the `FSH` probe is on `reproduce.py`'s probe quality exclusion list), `Dx × FSH_High` reaches p = 0.0089 (q = 0.10 over 84 interaction tests; p = 0.0032 in the earlier model on the same participants), but depends on Cornell (without Cornell, FSH and age interaction p = 0.13 and 0.41) and Columbia and Cornell disagree in the high-FSH stratum (I² = 70%–91%). These findings are consistent with an acquired change, though blood loss and intake were not directly tested.
- **Confounders & clinical CBC:** Pooled female `HAMP` depletion persists after exclusions for PPI/H2, pharmaceutical NSAIDs, SSRIs/SNRIs, all three classes combined (N = 34, -1.05 SD, p = 0.018), top-quartile multivitamins (-0.80, p = 0.0035), fasting, IBS, and continuous or top-20% trimming of the hepatic estrogen proxy (`SHBG/SERPINA6/AGT`); no `CRP` difference was detected (<45 +0.18 ± 0.47 SD). Adjusting NIH female `HAMP` for quadratic clinical `log2(Ferritin)` removes the residual (-0.091, p = 0.819). In Utah BioMapAI Quest labs, hemoglobin shows no case-control difference, serum vitamin B12 is higher (+0.72 SD, p < 1e-7, which may reflect supplement use; NIH B12 shows no difference), and within Utah female ME/CFS (N = 107) worse physical function tracks lower `MCHC` (rho = -0.237, p = 0.016), lower `MCH` (-0.232, p = 0.019), and higher `RDW` (+0.229, p = 0.020).
- **1,359-protein sex-by-diagnosis scan & 2-day CPET note:** 0 of 1,359 proteins (0 of 7,288 probes) pass proteome-wide FDR (λ_int = 0.979); the four iron proteins sit near the top as a re-description of the same four cohorts (with two non-independent ferritin aptamers). Both the sex scan and 2-day CPET (0/1,359 after median centering + PC1/PC2) used the mislabelled platelet probes and require re-running.

---

## 4. Iron, Menstrual, Thyroid, Sex-Hormone, and HPA-Axis Causal Genetics & Clinical Labs

Across 30 primary open-access GWAS exposures tested in 390 main forward-MR tests (strictly separating UKB-containing and zero-UKB/zero-FinnGen outcomes), **0 of 390** pass global BH-FDR (min q = 0.236) and **0 show sex differences (min p_diff = 0.054)**. Confidence intervals (not MDE80) identify disfavored effect sizes; MDE80 indicates power. Positive controls: `Ferritin -> IDA` (OR 0.636, p = 8.1e-10) and `TSH -> Hypothyroidism` (OR 2.901, p = 2.5e-87) are sound two-sample validations; `HMB -> IDA` and `Fibroids -> HMB` share FinnGen controls; fT3, total T3, `TIBC`, and binary E2 (above/below assay limit) were not detected in their control outcomes, fT4 and fT3:fT4 only by weighted median, and cortisol had no positive control, so their nulls are weaker evidence.

| Exposure (Unit) | `DecodeME_Female` OR [95% CI], p (MDE80) | Zero-Overlap Outcome OR [95% CI], p | Calibration note |
|---|---|---|---|
| `Ferritin_270k` (per SD) | 0.921 [0.82, 1.04], 0.17 (1.18) | NonUKB4: 0.960 [0.84, 1.10], 0.56 | Core 5 iron genes: 1.07 [0.75, 1.53]; 27 non-core: 0.70 (3.6e-5), fails NonUKB (0.90, p = 0.29) |
| `Hepcidin_91k` (per SD) | 1.035 [0.80, 1.34], 0.79 (1.44) | NonUKB4: 1.035 [0.84, 1.27], 0.74 | Moderate effects (~0.75–1.5/SD) remain open; `HAMP rs185716928` AoU 0.50–1.71 & 0.67–1.50 |
| `sTfR_45k` (per SD) | 1.033 [0.94, 1.14], 0.52 (1.15) | `NonFG`: 1.024 [0.96, 1.09], 0.46 | `TMPRSS6 rs855791` ferritin 0.42–1.45; `HFE C282Y` 0.50–1.02 |
| IDA_FG_R13 (per log-odds) | 1.050 [0.87, 1.27], 0.62 (1.31; 1.83/SD liab) | `NonFG`: 1.053 [0.95, 1.17], 0.34 | Binary unit; wide per-SD-liability bound |
| `HMB_Menorrhagia_FG` (per log-odds) | 1.088 [0.97, 1.22], 0.16 (1.18; 1.34/SD liab) | `NonUKB_NoFG`: 0.830 [0.73, 0.94], 0.004 | UK women & non-UK (~92–94% male MVP) disagree (p = 0.002); bleeding MR unsettled |
| `Hb` / `MCV` / `RDW` (per SD) | 0.999–1.041, p >= 0.17 (1.07–1.13) | NonUKB4: 0.979–1.046, p >= 0.13 | Well-supported nulls |
| `TSH` / fT4 / fT3 / fT3:fT4 (per SD) | `TSH` 0.99 [0.94, 1.06]; fT3:fT4 0.99 [0.88, 1.10] | NonUKB4/`NonFG`: 0.98–1.14 | Acquired low-T3 not tested; 2-SNP TT3 nominal opposite (1.25–1.34); fT3 0.72–1.14 |
| `Hypothyroidism_FG` (per log-odds) | 0.993 [0.96, 1.03], 0.70 (1.05; 1.10/SD liab) | `NonFG`: 1.005 [0.97, 1.04], 0.76 | Reverse ME -> hypothyroidism suggestive/unresolved (q = 0.066–0.071; GWS p = 0.80–0.95) |
| `Endometriosis` / `Fibroids` / `PCOS` | 1.00–1.09 (liability MDE80 1.25–1.28) | `NonFG`/`NonUKB`: 0.96–1.01 | `Menarche` (years) & `Menopause` (years) null (0.93–1.10) |
| `BioT` / `TotT` / `SHBG` / E2 | 0.95–1.06 (per SD; E2 binary detectability) | NonUKB4: 0.88–1.00 | Well-supported nulls for `T`/`SHBG` (MDE80 1.08–1.16); E2 weak |
| `Cortisol` (`CORNET`, per SD) | GW 1.15 [0.96, 1.38]; SERPINA6/1 cis 0.75–1.29 | `NonFG` cis: 1.05 [0.85, 1.30] | Effects up to ~1.3/SD in either direction remain open |

- **27 non-core ferritin variants sensitivity:** If the 40-row core/non-core ferritin split is added to the 390-test family, the 27 non-core ferritin variants pass in DecodeME women (OR = 0.70, p = 3.6e-5, q = 0.004), but do not replicate outside the UK (OR = 0.90–0.91, p = 0.29–0.35; pleiotropy is possible though not proven — non-replication is the stronger argument).
- **Heavy menstrual bleeding `LDSC rg`:** Female (+0.350 ± 0.057) and male (+0.347 ± 0.089) ME/CFS show no detected difference (±0.18), indicating shared inherited liability that does not depend on bleeding without testing whether blood loss contributes in women. Because the linearly subtracted ME/CFS GWAS removes fibromyalgia (rg = +0.59 with HMB), depression, and UK Biobank education, a fall to null (-0.105, p = 0.22) is expected arithmetically from their overlap and does not establish causal direction.
- **Clinical thyroid & cortisol chemistry:** `Utah` Quest `TSH` (146 vs 92: +0.125 [-0.14, +0.39], p = 0.35) excludes shifts beyond -0.14 to +0.39 SD, and `NIH` clinical `Total T3` (16 vs 21: +0.402 [-0.24, +1.04], p = 0.21) excludes a deficit larger than ~0.24 SD. `NIH` `TSH` (-0.53 to +0.84) and morning cortisol (0.35 vs 0.41 µg/dL, saliva-range values, -1.18 to +0.67) have wide intervals; plasma thyroxine is higher in `Utah` men (+0.75 SD, p = 0.003) and nominally lower in `Cornell` women (-0.52, p = 0.057).

---

## 5. Within-Patient Severity (Pending Platelet-Probe Re-Run), Lipids, and Aging Clocks

- **Within-patient step-adjusted severity (1,359 proteins; N = 143 S1, N = 105 S2 across Bergen + Cornell; Columbia lacks SF-36/`MFI`):** *Caveat: this exploratory script used the mislabelled platelet probes and needs re-running with real PF4/`PPBP`.* In the current run, endothelial and complement/EV markers are severity-flat inside ME/CFS; ANTXR2 (`15559-5`) is the top objective-step tracker (Meta +0.4715, FDR = 7.64e-7, SF-36 slope attenuating 66.4% to p = 0.183 on steps; LAMA2 attenuates 69.2% to p = 0.592; note steps correlate with SF-36 at r = 0.69, and only the within-patient slope — not the case-control drop — was step-adjusted). GSTM1 (`15395-15`, S2 q = 0.0157, common deletion needing genotype/MS verification) is the sole panel-wide S2 hit, while PROS1, `ALDOA`, FAM177A1, and `LEP` remain nominal (S2 q = 0.35–0.76).
- **Choline, plasmalogens, and C6-DC/C11:** Choline is lower across US plasma (k = 7, -0.186 SD, p = 0.0050), Bergen (FC = 0.883, q = 0.00074), and Appelman muscle (rest -0.693 SD, +24h -0.703 SD). `PC(P-16:0/18:2)` is lower in 4 of 4 assayed cohorts (N = 533, -0.393 SD, p = 4.55e-6; attenuates with Utah `SF-36 PF`, p = 0.087). Resting C6-DC/C11 is higher in US (1.40–1.55×) and Bergen (1.71×), dropping 24h post-CPET1 in Cornell (-0.961 SD).
- **Organ protein clocks & DNA methylation clocks:** 0 of 9 plasma organ protein clocks show accelerated aging (N = 272, organismal -0.37 yr, TOST ±1.5 yr p = 0.0079; UK Olink LC Ridge +0.19 yr, ElasticNet -1.39 yr). Across 4 deduplicated open methylation cohorts (`GSE93266`, `GSE111183`, `GSE156792`, `GSE327255`, N = 275 unique donors), 0 of 5 clocks show accelerated aging: `DunedinPACE` +0.0025 ± 0.0126 yr/yr (p = 0.843, unvalidated in PBMC/T-cells/saliva where cell-mix contamination alone shifted `GSE59489` by -0.145), `PhenoAge − Horvath` -1.00 ± 0.64 yr (p = 0.12), and direct age-residual clocks only in 75 saliva samples (`GSE327255`: Horvath +2.25, Hannum +0.50, PhenoAge +0.08, Zhang +0.83, powered only for >= 5.2–7.9 yr shifts).

---

## 6. Scope of `reproduce.py` & Upstream Data Access

`reproduce.py` uses real PF4/`PPBP` probes (`2697-7`/`4544-4`) and reproduces MMP9 (-0.54 under its adjustment model), ANGPT2, unloading proteins, female hepcidin/iron models (`--section hepcidin`), choline/`PC(P-16:0/18:2)`/`C6-DC`, and organ clocks. It does **not** contain NRP1, NOTCH3, HSPG2, CDH5, `VWF`, UK Biobank plasma, `MSV000098368`, the 1,359-protein severity/sex/CPET scans, or DNA methylation clocks. Obtain controlled-access files directly from **mapMECFS** (`U24NS105535`), **BioMapAI**, **Metabolomics Workbench** (`ST002000–ST002003`, `ST000450`), **Hoel et al. 2021/2026**, **Liew et al. 2025** (Zenodo 14772494), **Cervia-Hasler et al. 2024**, **Beentjes et al. 2025** (`PMC12254397`), **Beimers et al. 2026** (`MSV000098368`), **Bell et al. 2021**, **DecodeME** (`OSF rgqs3`), **Sterenborg et al. 2024**, **CORNET** (`GCST012087`), **Appelman et al. 2024**, **GTEx v8**, and **Human Protein Atlas**.
