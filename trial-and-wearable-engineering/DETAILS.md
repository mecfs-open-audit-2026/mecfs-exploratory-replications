# Technical Details: Clinical Trial Design and Wearable Engineering Audits

This companion document contains the full quantitative outputs for all seven sub-checks in `reproduce.py`, the cross-cohort objective-activity proteomics covariate evidence (`ANTXR2` and `LAMA2`), and methodological caveats summarized in [README.md](README.md). Research use only; not clinical advice. No small counts or range ends are printed.

---

## 1. Full Quantitative Outputs of `reproduce.py` Sub-Checks

### 1.1 `ranking-leakage` — Backward Leakage from Per-Day Rank Normalization
- **Design:** Self-contained simulation (`N = 450`, 3 days × 900 minutes per participant). Morning and shared 6-hour windows are drawn from identical distributions with higher true AR(1) roughness on short days.
- **Result:** Under a frozen baseline scale, the shared-window contrast is `+0.09985 [+0.09577, +0.10393]`. Applying per-day rank normalization flips the sign to `-0.10733 [-0.11117, -0.10350]`. Replacing only future afternoon hours shifts the morning score by -0.16078, and Shapley decomposition attributes +171.3% of the net reversal to later afternoon records (-71.5% shared window, +0.2% morning).

### 1.2 `pulse-twins` — Observational Equivalence of Movement-to-Pulse Lags
- **Design:** Exact mathematical covariance rotation across lags -18..18 plus public Bergen daily resting pulse (`PLoS ONE 2022`, `pone.0274472.s005.xlsx`, `N = 27`).
- **Result:** A latent-state lag model and a direct delayed-reversal model achieve identical cross-covariances (`max |Cov_A - Cov_B| = 6.939e-18`, spectral density lower bound 0.4724) and identical daily step-to-pulse slopes (`D1 = +0.0680`, `D2 = -0.0310`, `D3 = -0.0420`). Applying lag-heavy smartwatch daily resting-heart-rate smoothing flips `D2` from -0.0310 to +0.0223 without any physiological change. In public Bergen daily resting pulse (`s005.xlsx`, `N = 27`), empirical slopes are `D1 = +0.0570 [+0.0332, +0.0808]`, `D2 = +0.0474 [+0.0045, +0.0902]`, and `D3 = +0.0231 [-0.0270, +0.0732]`.

### 1.3 `pacing-math` — Heart-Rate Pacing Formula Geometry
- **Design:** Self-contained synthetic cohort (`N = 1,000` per phenotype) comparing `Karvonen 50% HRR`, `55%/60% APMHR`, `Workwell RHR + 15`, and `min(RHR + 20, 0.55 × APMHR)` across three synthetic profiles: chronotropic incompetence (`CI = 0.62`, where the simulated anaerobic threshold is set roughly 14 bpm above resting heart rate), normal chronotropy (`CI = 0.85`), and high-RHR POTS-like (`CI = 0.92`).
- **Result:** In the simulated low-CI profile (where the threshold assumption favors `RHR + 15` by design), `Karvonen 50% HRR` overshoots the simulated threshold by `+39.3 bpm` (100.0% > +10 bpm) versus `Workwell RHR + 15` (`+1.2 bpm`, 0.0% > +10 bpm). In the other two simulated profiles (`CI = 0.85` and `CI = 0.92`), `RHR + 15` sits 18 to 22 bpm below the simulated threshold—a mathematical consequence of how fixed resting-offset formulas behave relative to those assumed synthetic thresholds (not a clinical pacing rule). Empirical patient-level CPET + tilt-table evaluation uses controlled-access cohorts and is omitted from this public script.

### 1.4 `power-sim` — 28-Day `log(Steps)` Precision & Analytic J2R Power Approximation
- **Source:** Public Bergen wearable dataset (`PLoS ONE 2022`, `10.1371/journal.pone.0274472`, `s003`, `s005`, `s006`, `N = 27`).
- **Test-retest precision (`N = 26–27`):** `28d log(Steps)` achieves `r(0, 24w) = 0.8990` (unexplained variance `1 - r² = 0.1919`) versus `7d Raw Steps` `r = 0.7002` (`1 - r² = 0.5097`) and `SF-36 PF` `r = 0.7376` (0.4560, `N = 26`). Comparing the best and worst of five tested step windows gives a variance-reduction ratio of **2.66 (95% CI 1.1 to 6.0)** assuming an identical standardized effect on both scales; for an equal 15% proportional step gain, the efficiency ratio is **1.7 (95% CI 0.7 to 4.0)**. Empirical missingness across 162 28-day blocks (4,536 days) is 0.99% (`>= 24/28 days` observed in 98.1%).
- **Paired Fitbit vs SenseWear (`s006.xlsx`, `N = 26`, 421 days):** Fitbit averages `+982 steps/day` higher than SenseWear (the original paper reports 974; mean +36.7%, median +30.0%, `r = 0.947`). Across participants, percentage overcount does not significantly correlate with activity level (`per-person ρ = -0.27, p = 0.18`; day-level correlation is avoided because repeated days are non-independent and percentage error shares its denominator).
- **Analytic J2R power approximation (`N = 120`, `α = 0.025`, `d = 0.50`):** Drawing test statistics analytically under jump-to-reference attenuation (rather than simulating patient-level longitudinal multiple imputation), 20% J2R dropout yields 99.2% digital-only and 99.6% dual-primary power for `28d log(Steps)` versus 76.4% and 93.6% for `7d Raw Steps`; at 47% J2R dropout, 76.4% and 91.5% versus 36.6% and 83.2%.

### 1.5 `lincs-antagonism` — Cross-Tissue LINCS L1000 Correlation & Permutation Floor
- **Source:** Externally supplied pre-scored SigCom LINCS `l1000_mean_cp` matrix (33,608 compounds × 6 tissue tracks; query signatures are not bundled inside `reproduce.py`).
- **Result:** Cross-tissue compound scores split into opposing poles: `CD14_Mono ↔ Vascular ρ = +0.5898` and `CD8 ↔ Muscle ρ = +0.4797`, whereas `CD14_Mono ↔ Muscle ρ = -0.4136`, `Vascular ↔ CD8 ρ = -0.3583`, and `Vascular ↔ Muscle ρ = -0.4288`. Across 33,608 compounds, 0 pass BH-FDR < 0.05 (3-axis perm `min q = 0.6721`, 4-axis perm `min q = 0.9781`, 4-axis Gaussian `min q = 0.0520`). *Important statistical caveat:* with 50,000 permutations, the smallest possible BH-adjusted q-value for a single compound is `33,608 / 50,001 = 0.6721` (at least 14 tied top compounds would be needed to clear `q < 0.05`), so the permutation test had too few draws to detect a single compound alone. In addition, LINCS profiles transformed cancer lines exposed at ~10 µM.

### 1.6 `did-gate` — One-Arm vs Two-Arm Biomarker Pass Criteria
- **Design:** Self-contained 30,000-replicate simulation and exact noncentral-t power calculation (`n = 20/arm`), using assumed assay means (`patient 1.38 → 1.06 → 1.34`, `baseline control 1.00`) and assumed standard deviations (`SD = 0.0783` optimistic, `SD = 0.15` realistic).
- **Result:** A one-arm depletion/reconstitution pass rule passes identically (99.68% standalone 30k reps; 99.75% full-grid lock) whether 84.2%, 50.0%, 23.2% (proportional loss), or 0.0% (equal absolute loss, `control 1.00 → 0.68`) of the 0.38 patient–control excess disappears. Requiring a two-arm paired Difference-in-Differences (`Δ[Patient - Control]`) plus ratio gate reduces false passes to 0.0% at 0% and 23% excess loss, while showing `n = 20/arm` provides only 35.3% power (`α = 0.01` one-sided, `SD = 0.0783`; 9.5% at `SD = 0.15`) to confirm `> 50%` excess removal under a plausible `h = 0.08` control drop (63.2% excess erased).

### 1.7 `faers` — Live OpenFDA Spontaneous-Report Disproportionality
- **Source:** Live OpenFDA FAERS API (`All = 21,054,159`; `HCP = 10,076,796`; `>= 65y HCP = 2,358,051` at snapshot). Spontaneous reports cannot establish incidence or causality.
- **Reproduced all-salt RORs [95% CI] and co-prescribing caveats:**
  - `Midodrine` supine hypertension: `>= 65y HCP 489.41 [304.53, 786.55]`; `HCP 476.44 [320.52, 708.19]`.
  - `Fludrocortisone` supine hypertension (`HCP 359.41 [224.46, 575.50]`) and hypokalaemia (`HCP 4.60 [3.77, 5.61]`): **strong co-reporting caveat**—excluding reports that also name midodrine or droxidopa lowers the fludrocortisone supine-hypertension ROR from 359 to `20 [2.8, 141]` on very few reports.
  - `Pyridostigmine` supine hypertension (`HCP 4/5,122, ROR 66.71 [24.62, 180.76]`): likewise reflects neurogenic orthostatic-hypotension co-prescribing with concurrent pressors.
  - `IV FCM` vs `IV FDI` hypophosphataemia: `All 447.23 [418.89, 477.49]` vs `59.64 [42.84, 83.03]`.
  - `Metoclopramide` tardive dyskinesia (`HCP 3.13 [2.53, 3.88]`); `Haloperidol` EPS (`HCP 39.93 [38.02, 41.93]`).
  - *Saccharomyces boulardii* fungaemia/sepsis (`All 4.28 [2.98, 6.15]`): nearly all contributing reports list sepsis rather than isolated fungaemia, and sepsis or critical illness may be the reason the product was administered rather than a caused event.

---

## 2. Objective Activity (Step Count in Bergen, Active Minutes in Cornell) as a Proteomic Trial Covariate (`ANTXR2` & `LAMA2`, True-`PF4`/`PPBP` Re-Run)

*Provenance note:* Earlier exploratory runs used mislabelled platelet probes (`2785-15` `CCL8` and `4152-58` `KLKB1`); we have now completed our own side-by-side re-run using the true platelet alpha-granule probes **`PF4` (`2697-7`)** and **`PPBP` (`4544-4`)** (`r = 0.434–0.968` across all 4 cohorts vs `|r| <= 0.147` for the old probes; see [`../proteomics-iron-lipids-clocks/DETAILS.md`](../proteomics-iron-lipids-clocks/DETAILS.md)). This re-run is our own and has **not yet been audited by an independent external checker**.

Across 1,359 validated (`ProteinBridge`-clean) SomaScan proteins in ME/CFS patients (`S1` spans three cohorts / `N = 142` ME across Bergen + Cornell + NIH for `441` of `1,359` probes, and two cohorts / `127` patients for the other `918` probes — including `ANTXR2`, `LAMA2`, `GSTM1`, and `MDGA2`; `S2` and direct objective activity [step count in Bergen, active minutes in Cornell] span two cohorts / `N = 104` ME across Bergen + Cornell; plus `N = 92` Cornell ME + HC with wrist actigraphy):

| Protein (`SeqId`) | CC (`Old -> True`; `cc_k`) | Within-ME `S1` (`True`, `p`, `q`, `I²`) | Within-ME `S2` (`+Activity`, `p`, `q`) | Pooled ME Activity Atten | Direct Activity FE (`True`, `p`, `q`) | Cornell `N = 92` CC Activity Atten `[Boot 95% CI]` |
|---|---:|---:|---:|---:|---:|---|
| **`ANTXR2`** (`15559-5`) | `-0.701 -> -0.715` (`3 coh`) | `-0.355` (`9.1e-6`, `q = 0.0044`, `I² = 89%`, `RE p = 0.16`) | `-0.132` (`0.196`) | **66.5%** | **`+0.513` (`3.76e-10`, `q = 5.12e-7`)** | **57.8% `[+18.7%, +161.0%]`** |
| **`LAMA2`** (`18347-15`) | `-0.590 -> -0.566` (`3 coh`) | `-0.150` (`0.074`, `I² = 82%`) | `-0.002` (`0.986`) | **98.6%** | `+0.182` (`0.048`) | `9.2% [-70.4%, +171.0%]` (imprecise) |
| **`GSTM1`** (`15395-15`, comparator) | `+0.072 -> +0.073` (`3 coh`) | `-0.264` (`0.0070`, `I² = 0%`) | `-0.519` (`3.9e-5`, `q = 0.0529`) | -40.7% | `+0.007` (`0.954`) | NA (CC null `+0.024`) |
| **`PROS1`** (`2700-56`, comparator) | `-0.058 -> -0.037` (`4 coh`) | `-0.299` (`3.5e-4`, `q = 0.080`, `I² = 0%`) | `-0.263` (`0.039`) | 14.6% | `+0.183` (`0.076`) | NA (CC null `+0.091`) |
| **`ALDOA`** (`5864-10`, Cornell plasma drop) | **`-0.335 -> -0.113`** (`4 coh`) | `-0.113` (`0.0075`, `q = 0.466`, `I² = 84%`, `RE p = 0.12`) | `-0.026` (`0.615`) | 75.8% | `+0.150` (`0.0012`) | NA (Cornell CC `+0.046`; serum unchanged) |
| **`LEP`** (`8484-24`, within-ME null) | `+0.249 -> +0.217` (`4 coh`, `p = 0.001`) | `+0.059` (`0.265`, null) | `+0.069` (`0.334`, null) | 15.2% | `-0.082` (`0.172`) | `66.5% [-114.3%, +319.9%]` |

In this true-`PF4`/`PPBP` re-run, **`ANTXR2` remains the top activity-associated protein after the probe correction** (104 patients, two cohorts — Bergen step count +0.612, p = 7.8e-7, within-ME attenuation 55.6% [95% CI +16.8%, +104.9%]; Cornell active minutes +0.360, p = 0.0083, case-control attenuation 57.8% [+18.7%, +161.0%]; not tested outside the scan; within-ME `S1` shows high heterogeneity across the two cohorts, I² = 89%, Cornell -0.10 vs Bergen -0.59, RE p = 0.16, as do other `S1` fixed-effect hits `NPPB` I² = 78% and `KIT` I² = 95%, signs + - -), and removing true platelet noise expands direct-activity BH-FDR hits from 5 to **11** (led by `ANTXR2`, `HMOX1` +0.377, `ENPP5`, `CLEC3B`, `CCL22`, `COMP`, `A4GNT`, `FAP`, `CCL16`, `VWC2`, `PIR`). For **`ALDOA`**, the pooled fixed-effect estimate falls 60%–67% (S1 q = 0.025 to 0.466, S2 p = 0.615), driven by Cornell plasma (-0.03; pooled SE shrinks 0.073 to 0.042); the two serum cohorts are unchanged (Bergen -0.40, NIH -0.29; I² 0% to 84%, RE p = 0.12; Bergen activity correlation +0.46, p = 6e-6). Within-patient **`LEP`**, never significant after correction, is now clearly null (p = 0.265/0.334), while the case-control difference (+0.22, p = 0.001, 4/4 positive) is unchanged; **`GSTM1`** moves from S2 q = 0.009 to borderline q = 0.0529 (0 S2 FDR hits; still requiring mass-spectrometry and deletion-genotype verification), and `PROS1` stays nominal (S2 p = 0.039). *Caveat:* this re-run is not bundled in `reproduce.py`, has not yet been externally checked, and Bergen healthy controls lack matching actigraphy. In an additional local proteomics follow-up *(own local analysis, not yet externally audited; no raw table in this repository)*, `ANTXR2` ranks #4 UP proteome-wide in the HERITAGE 20-week endurance-training SomaScan study (`Robbins/Mi 2023`, N = 654, t = +11.24, p = 7.1e-27), and 5 of 8 top ME/CFS-depleted divergent proteins (`ANTXR2`, `NOTCH3`, `CD248`, `MYL3`, `MYOC`) sit among the top 306 training-UP proteins (OR = 24.50, p = 5.21e-5; `COMP` also drops -36% by Day 5 of healthy bed rest), with 0 of 8 genetically causal — reinforcing why objective physical activity is an essential trial covariate (`COMP`, `CD248`, `ANTXR2` attenuate 51%–78% to null in Cornell actigraphy; details in [`../proteomics-iron-lipids-clocks/DETAILS.md`](../proteomics-iron-lipids-clocks/DETAILS.md)).

---

## 3. Companion Trial-Design Safeguards & Usage Reference

- **Dual-baseline safeguard (`home + rested pretest`):** In Cornell 2-day CPET symptom diaries (`n = 72`), Day-8 PEM worsening (`>= 2` points) classified 33 of 72 (45.8%) patients as worse relative to a rested pre-test baseline versus a much lower rate relative to an earlier ordinary home questionnaire—requiring both baselines in future PEM challenge and treatment protocols.
- **Sex-stratified block randomization (`NCT03674541`):** The clinical trial registry itself documents a randomization error producing severe sex imbalance across arms (6 male participants allocated exclusively to placebo) and states that men were excluded from the primary analysis (an exclusion noted in the registry and a conference abstract, though omitted from the published abstract and unforeseen in the September 2020 analysis plan), shifting primary `ΔVO2peak` from `+53.6 mL/min (p = 0.043)` in 39 women to `+12.1 mL/min (p = 0.690)` across all 45 randomized participants.

```bash
# Full live run with all optional public inputs:
python reproduce.py --check all --bergen-dir ./data \
  --lincs-file /path/to/l1000_matrix.tsv.gz --live-faers
```
