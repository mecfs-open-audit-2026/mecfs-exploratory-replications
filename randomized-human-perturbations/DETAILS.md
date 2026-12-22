# Technical Details: Randomized Human Perturbations and Intervention Benchmarks

This companion file contains full quantitative breakdowns, CLI instructions for locally supplied public files, contextual cultured astrocyte-line `ATRA` perturbation tables (`GSE252527`), and the late-2026 blinded clinical-trial benchmark summarized in [README.md](README.md). Research use only; not clinical advice.

---

## 1. Detailed Results for the Six `reproduce.py` Sub-Checks

### 1.1 `thalamus` — Randomized Sleep Loss & Eye State in Healthy Adults
- **Sources:** [Wen et al., *Nat Commun* 2026](https://www.nature.com/articles/s41467-026-75661-x) ([OSF `ayj72`](https://osf.io/ayj72/), `dataset1_connectivity.pkl` ~166 MB and `dataset2/3/4` ~41–59 MB each); [Stockholm sleep crossover](https://www.nature.com/articles/s41598-017-09744-7); [eye-state fMRI](https://link.springer.com/article/10.1186/s40708-026-00305-1) (Brainnetome-246).
- **Stockholm randomized sleep restriction (`n = 78`: 42 aged 20–30 and 36 aged 65–75):** Thalamo-sensorimotor `-0.0359 [-0.0598, -0.0120]`, visual `-0.0162 [-0.0341, +0.0018]`, joint `-0.0260 [-0.0455, -0.0065]` (97.5% CI). *Source context:* the original Stockholm paper excluded 15 participants for head motion (`n = 53`) and reported no family-wise 0.05 thalamic seed effect; our re-analysis uses all 78 participants in the public OSF connectivity archive.
- **Wen D1 randomized sleep deprivation (between-person task fMRI with global signal regression, `n = 151`; recovery morning sample smaller):** Morning sensorimotor difference `-0.0474 [-0.0771, -0.0176]`, recovery change `+0.0413 [+0.0153, +0.0673]`, next morning `-0.0091 [-0.0366, +0.0183]`.
- **Eyes open minus closed (`n = 131`, no GSR):** Bilateral motor `+0.0161 [+0.0046, +0.0276]`, visual `+0.0284 [+0.0155, +0.0414]`, joint `+0.0223 [+0.0109, +0.0336]`.
- **Interpretation limit:** All participants were healthy volunteers; applying acute healthy sleep loss to resting thalamic hyperconnectivity claims in ME/CFS is an analogy, and Chai/PDC archives carry fixed-order/label caveats.

### 1.2 `siltuximab` — Randomized IL-6 Blockade in iMCD vs COVACTA & Bergen Pilot
- **Sources:** [Pierson et al., iMCD siltuximab RCT](https://pmc.ncbi.nlm.nih.gov/articles/PMC9700691/) ([Zenodo `7010937`](https://zenodo.org/records/7010937), filename `Source_Data_Zenodo.xlsx`; if `--download` encounters a 404 on a cached URL, pass `--siltuximab-file /path/to/Source_Data_Zenodo.xlsx`); [COVACTA](https://pmc.ncbi.nlm.nih.gov/articles/PMC10470387/); [Bergen daratumumab pilot](https://doi.org/10.3389/fmed.2025.1607353) (`Table_1.xlsx`).
- **Day 8 baseline-adjusted ANCOVA (48 drug vs 23 placebo, log2, HC3 SE):** `HRG (4996-66)` `+0.3415 [+0.2100, +0.4730]` (p = 2.12e-6), `CD27 (5412-53)` `+0.1803 [+0.0792, +0.2814]`, `MAP2K4 (5242-37)` `+0.3429 [+0.1507, +0.5352]`, equal-weight 3-assay mean `+0.2889 [+0.1705, +0.4074]`, `ALB_soma` `+0.2142 [+0.1113, +0.3172]`, **albumin-subtracted mean `+0.0337 [-0.1010, +0.1684]`** (no single assay keeps a shift after albumin subtraction), `SAA1` -2.2409, `CRP` -28.32. Joint equal-shift `F(2, 66) = 10.877`, p = 8.26e-5.
- **Day 64 (48 vs 20):** `HRG` +0.2568, `CD27` +0.1215, `MAP2K4` +0.4144, albumin-subtracted mean `+0.0088 [-0.1403, +0.1579]`.
- **Cycle-4 clinical immunoglobulins (`n = 68` pairs: 46 drug vs 22 placebo, baseline + steroid adjusted, HC3 SE):** `IgA/IgM` ratio `0.815 [0.724, 0.917]` (-18.5% [8.3%, 27.6%], p = 0.00098), `IgA` `0.674 [0.590, 0.770]`, `IgM` `0.857 [0.757, 0.971]`, `GeomMean(IgA, IgM)` `0.773 [0.691, 0.864]`, `IgG (n = 71)` `0.713 [0.620, 0.821]`. **Important distinction from Bergen pilot:** under siltuximab, `IgG` falls nearly as much as `IgA` (`IgA/IgG = 0.98 [0.88, 1.09]`) while `IgM` is relatively spared; in Bergen's 10-person open daratumumab pilot (`Table_1.xlsx`, `n = 10`), `IgG` fell least (week 4: `IgA -67%`, `IgM -46%`, `IgG -29%`; `IgA` fell proportionally more than `IgM` at 48 of 49 paired visits; week-4 loss Spearman r vs week-0 to week-32 DSQ-SF improvement: `IgA +0.77 [0.24, 0.95]`, `IgM +0.68`, combined +0.63, `IgA - IgM -0.23 [-0.77, 0.50]`).
- **COVACTA-down unweighted overlap (`k = 13` assays):** Day 8 `-14.3% [-19.3%, -8.9%]`, Day 64 `-16.4% [-22.1%, -10.2%]`.
- **Omitted Tier B scaling:** Scaling the 3-protein siltuximab shift into Bergen CycloME responder-vs-nonresponder units requires clinical responder weights from the 35-person CycloME subset not in public sheets.

### 1.3 `rituxme` — RituxME 6-Year Washout & Counterfactual Variance Bounds
- **Source:** [RituxME 6-year follow-up, *PLOS ONE*](https://doi.org/10.1371/journal.pone.0307484.s004) (Trial 1, `n = 112` of 151 randomized efficacy cohort: 58/75 active, 54/74 placebo).
- **Washout (`m18 → y6`):** `SF-36 PF` loss SD 20.90 active vs 17.48 placebo (variance difference `+131.2 [-130.1, +405.0]` vs +400 predicted under large transient responders); `Cov(steps_k, PF_loss)` +1.642 vs +5.874 (diff `-4.231 [-17.724, +8.785]` vs +24 predicted).
- **Counterfactual composite `M = (ΔPF/20 + Δsteps/1200)/2`:** Mean diff `-0.215 [-0.734, +0.261]`; SD 1.038 active vs 1.595 placebo (independent-responder prediction 1.882, gap `-0.844 [-1.393, -0.343]`; bootstrap variance difference -3.6 to +0.1; Brown–Forsythe p = 0.21; median absolute deviation 0.60 in both arms); upper correlation bound `r(R, placebo) <= -0.759 [-0.899, -0.411]` for `SD(R) >= 1`.
- **Sensitivity & limits:** Active-arm missingness (58/75) requires `k = 3.33` SD ratio or `|h| = 3.75` mean shift to reverse; placebo missingness (54/74) and the placebo tail also drive the variance contrast. Omitting Center 1 (`n = 86`) yields SDs 1.09 vs 1.05 (variance diff +0.092, `r_max = -0.433`), which does not reject e.g. 20% responders gaining ~2.2 units balanced by small shifts in the rest. Moreover, benefit concentrated in patients who would otherwise have worsened is mathematically compatible with equal variance.

### 1.4 `bc007` — `reCOVer` Post-COVID RCT & Unassisted Assay-Loss Subgroup
- **Source:** [reCOVer RCT, *eClinicalMedicine* 2025](https://doi.org/10.1016/j.eclinm.2025.103358) (`mmc2.docx`, `n = 30` post-COVID syndrome). Embedded scatter coordinates match published table means/SDs within `< 0.0051`.
- **Randomized trial result:** Rovunaptabin favored the drug over placebo on three unadjusted fatigue scales: Fatigue Severity Scale (`FSS`) `-0.43 [-0.75, -0.11]`, Bell `+7.5 [3.4, 11.6]`, and FACIT `+2.9 [0.2, 5.7]`, with no statistically significant difference on Chalder Fatigue, DSQ-PEM, or 6-minute walk (no multiplicity correction).
- **Observational autoantibody-assay loss:** 16 of 30 participants lost both measured GPCR-autoantibody signals by day 7 (`V5`) and remained negative at day 28 (`V7`). Assay loss occurred as often on saline (`9 of 16`) as on active drug (`7 of 14`), showing the assay did not track treatment. In the saline-first early-loss subgroup (`n = 9`), mean `FSS` moved from 6.32 to 6.47 versus 6.33 to 5.98 in saline-first participants who stayed assay-positive (`n = 7`). This subgroup is observational within the saline arm and does not test active clearance.

### 1.5 `imatinib` — `CounterCOVID` Acute Hospitalized COVID-19 RCT
- **Source:** [CounterCOVID, *Nat Commun* 2024](https://doi.org/10.1038/s41467-024-44986-w) (`PMC10811341` `MOESM6_ESM.xlsx`; 480 passing samples, 318 hospitalized acute COVID-19 participants: 249 admission, 231 day 2–3, 162 pairs).
- **Treatment shift (`log2(CD248/ANTXR2)`, `15491-20` / `15559-5`):** Baseline-adjusted paired treatment shift is **-0.0914 [-0.2193, +0.0366] (p = 0.161, `n = 162` pairs)**; unadjusted day 2–3 cross-sectional contrast is `-0.2025 [-0.3653, -0.0397]` (p = 0.015, `n = 231`).
- **Prognostic tracking:** Adjusted logistic odds ratios per admission SD of `log2(CD248/ANTXR2)` are `OR = 2.59 [1.90, 3.52]` (p = 1.42e-9) for day-9 adverse status (98/231, which includes patients still requiring simple supplemental oxygen) and `OR = 1.96 [1.42, 2.69]` (p = 3.87e-5) for day-28 adverse status (49/231). Note that projecting the controlled-access 1,188-assay ME/CFS direction onto CounterCOVID is omitted from this public suite.

### 1.6 `iron` — Renal HIF-PHI Active-Comparator Trials & `EFFECT-KTx` IV Iron RCT
- **Sources:** ClinicalTrials.gov API v2 (`NCT02876835`, `NCT02879305`, `NCT03029208`, `NCT02021318`, `NCT02278341`, `NCT02273726`); [EFFECT-KTx, *PMC13571158*](https://pubmed.ncbi.nlm.nih.gov/42733564/) (`mmc3.pdf`).
- **Six open-label CKD HIF-PHI vs ESA trials (9,343 enrolled, 6,473 with vitality):** Both arms treated anemia to nearly equal hemoglobin (`+0.15 [+0.11, +0.18] g/dL`, heterogeneous `I² = 90%`). Across published registry scale codings (roxadustat scaled ~2.1x vs daprodustat), `VT` is `-0.33 [-0.71, +0.05]` and `PF` is `+0.01 [-0.39, +0.41]`; harmonized to a single norm-based scale, `VT` is `-0.59 [-1.29, +0.11]` and `PF` is `-0.07 [-0.79, +0.65]`. Because both arms corrected anemia, these trials compare drug classes rather than anemia correction itself.
- **`EFFECT-KTx` IV iron vs placebo in iron-deficient kidney-transplant recipients (week 24):** Ferritin ratio `12.47 [10.46, 14.84]`, TSAT `+17.4 [+14.1, +20.7]` percentage points, Hb `+1.1 [+0.8, +1.5] g/dL`, CIS fatigue `-0.03 [-0.30, +0.23] SD` (`-0.80 [-7.20, +5.60]` points), 6-minute walk `+9.00 [-10.00, +28.00] m`. Fatigue gains above ~0.3 SD are unlikely in iron-deficient kidney-transplant recipients; ME/CFS and delayed PEM were not tested.

---

## 2. Contextual Public Perturbation: Immortalised Human Astrocyte Lines (`GSE252527`, `ATRA` in Culture)

In `GSE252527` (immortalised human astrocyte lines — an engineered `IDH1` wild-type / `R132H` pair — in culture, `1 µM ATRA` vs `DMSO` at 48 h, the only time point; three cultures per arm in two related lines labelled `IDH-WT` and `IDH-MUT` in the record), independent re-derivation from the count table confirmed that the samples annotated as retinoic-acid-treated show very low expression of classic response genes (`CYP26A1`, `RARB`, `DHRS3`, `TGM2`, `STRA6`; tens to hundreds of times lower in both lines; 9 of 11 pre-chosen RAR response genes run opposite while `CRABP2` runs the other way and `RARA` is flat) and the samples annotated as vehicle show high expression, so the treatment annotation and the expression data appear to be opposite. We therefore analysed the samples with the opposite labelling (this is our inference, not something the record states; **under the deposited labels, `UGP2` is `-0.44`**). Among the 29 arms we assembled by hand (not a systematic search; p-values uncorrected), this was one of the few with higher `UGP2`:

| Cell System (`GSE252527`, 1 µM `ATRA` at 48 h only time point; samples re-labelled by response genes, opposite to record's annotation; -0.44 as deposited) | Positive Control (re-labelled) | `UGP2` log2FC [95% CI] *(re-labelled; opposite as deposited)* | `UGP2` p | Companion Shifts (re-labelled; no genotype-specific claim) |
|---|---|---:|---:|---|
| Immortalised astrocyte line (labelled `IDH-WT`, 3 cultures/arm) | `CYP26A1` +5.49 | +0.454 [+0.110, +0.798] *(re-labelled; -0.454 as deposited)* | 0.0227 | `PPP1R3C` +1.015 (p = 0.0099), `GYG1` up, `PYGB` -0.472 (0.031); `PGM1`/`GYS1`/`GBE1` unchanged; `AGL` (+0.547) is a debranching (breakdown) enzyme; `SLC2A1` +0.039 (inconsistent across lines) |
| Immortalised astrocyte line (labelled `IDH-MUT`, 3 cultures/arm) | `DHRS3` +4.48 (Welch p = 2.5e-7) | +0.431 [+0.345, +0.517] *(re-labelled; -0.431 as deposited)* | 0.0019 | `PPP1R3C` +0.44 (p = 0.076), `PGM1` -0.02 (0.87), `SLC2A1` -0.57 (0.07); pooled 6-vs-6 ignoring line +0.443 (p = 0.0076; line-adjusted +0.46 [+0.32, +0.59]; samples re-labelled opposite to record, -0.44 under deposited labels) |

*Calibrated interpretation & limits:* Under opposite labelling, **`UGP2` RNA was about 1.4-fold higher, a change of a size shared by about a third (`30.6%`) of expressed genes** (`58%` change at `p < 0.05`, rank 2,071st by `|t|`). `PPP1R3C` and `GYG1` rose and `PYGB` fell, whereas `PGM1`, `GYS1`, and `GBE1` were unchanged, other `PPP1R3` subunits (`B/D/E/F/G`) fell, `AGL` is a debranching (breakdown) enzyme rather than anabolism, **glycogen-synthesis genes as a set were not shifted relative to matched random sets (`p = 0.09`; breakdown genes 5 up, 5 down)**, and `SLC2A1` showed no consistent change. Moreover, `ATRA` does not consistently raise `UGP2` across human cohorts (8-cohort pool with usable annotation excluding `GSE252527`: `-0.239 [-0.570, +0.093], p = 0.16`; 9-cohort pool incl. re-labelled `GSE252527`: `-0.158, p = 0.31`; 4 independent neural cohorts excl. `GSE252527`: `-0.299, p = 0.36`), lowers `UGP2` in human striated iPSC-cardiomyocytes via `RARA` (`GSE176303` `-0.965, p = 0.027`), lowers `UGP2` in glioblastoma cells (`GSE61002`, `-0.294, p = 0.015`), and in these lines also raises `DDIT4` (`+0.869`; see [`../ugp2-nt5c2-muscle-splicing/DETAILS.md`](../ugp2-nt5c2-muscle-splicing/DETAILS.md)). `PPARA` agonists (`WY-14643` in `GSE17251` primary human hepatocytes) raise `UGP2` (+0.362 to +0.432) but suppress `PPP1R3C` and `GYS1` (a hepatic fasting pattern). This is an in-vitro probe rather than a clinical recommendation.

---

## 3. Contextual Late-2026 Blinded Long COVID RCT Ledger

Tracked in full in the companion audit repository, of **29 listed blinded Long COVID trials (`N = 4,244`; no ME/CFS trial is in this table)**, **27 found no significant benefit on their main outcome** (this is not a complete census; at least ten further published blinded trials are not yet audited there):
- **`PreVitaCOV` (`NCT05638633`, `PMC13720163`, Gagyor et al., *eClinicalMedicine* Oct 2026; `N = 323` / 310 analyzed, quadruple-blind 2x2 low-dose prednisolone + vitamins B1/B6/B12 x 28 days):** B vitamins were null (p = 0.85). Prednisolone broke the Day-28 statistical null on the primary PROMIS score (`-1.4 [-2.5, -0.4], p = 0.008`) and 1-minute sit-to-stand (`+1.8, p = 0.005`) with intact blinding, yet fell below the pre-specified 3.0-point minimal clinically important difference (MCID), faded to non-significance off-drug at Day 60 (p = 0.35) and Day 180 (p = 0.38), and increased total adverse events by +24.5%.
- **Late-2026 blinded chronic additions:** `Baden RECOVER-VITAL` (`PMC13673146`, `N = 964/959` mITT, 15d/25d Paxlovid: all 3 primary endpoints null; exercise secondary worse on 25d Paxlovid `-13.8%, p = 0.01`), `Puntmann Myoflame-19` (`PMC13424660`, `N = 279`, Losartan+Prednisolone: primary ΔLVEF null `+0.74 pp, p = 0.10`), `Temelimab` (`NCT05497089`, `N = 203`, anti-HERV-W mAb: null, placebo beat drug), `Ginseng Guben` (`ChiCTR2300069518`, `N = 264`: null p = 0.404), `Photobiomodulation` (`PMC12947646`, `N = 43`: null p = 0.088), and `VSL#3` (`PMC13455643`, `N = 53` rand / 48 per-protocol: small caveated PP nominal positive, p = 0.0374).

---

## 4. Full Command Reference for Local Public Files

```bash
python reproduce.py --check all \
  --thalamus-dir /path/to/thalamus_public \
  --siltuximab-file /path/to/Source_Data_Zenodo.xlsx \
  --covacta-file /path/to/mmc2.csv \
  --iga-igm-file /path/to/Table_1.xlsx \
  --rituxme-file /path/to/longterm.xlsx \
  --bc007-file /path/to/mmc2.docx \
  --imatinib-file /path/to/41467_2024_44986_MOESM6_ESM.xlsx \
  --iron-dir /path/to/iron_public
```
