# Dynamic Post-CPET, Resting Disability-Gradient Metabolomics, and CSF Replications

> **Research use only — not clinical advice:** All analyses in this module are strictly exploratory and hypothesis-generating for scientific research, not medical advice, diagnostic guidance, or treatment recommendations.

**Immediate 100% Public Live Verification (`--public-only`) + Full Controlled-Access (`mapMECFS` / NIH) Reproduction Suite.**

**Data access & privacy notice:** **No controlled-access data, raw participant/sample identifiers, or hardcoded fallback results are included in this folder.** Running `reproduce.py --public-only` (or `reproduce_appelman_postpem.py`) live-downloads the public **Appelman et al. 2024 (*Nat Commun*)** skeletal muscle & whole-blood Source Data workbook (`MOESM4_ESM.xlsx`), verifies SHA-256 integrity, and executes cleanly with zero credentials. Running controlled-access sub-checks without authorized local files exits cleanly with status `2` and prints upstream access instructions. All outputs are strictly aggregate statistics.

---

## Quickstart

```bash
pip install -r requirements.txt

# 1. 100% PUBLIC — runs immediately with zero credentials (Appelman 2024 post-PEM muscle & blood):
OMP_NUM_THREADS=1 python3 reproduce.py --public-only --cache-dir ./cache --out-dir ./results
# Equivalent standalone public companion script:
OMP_NUM_THREADS=1 python3 reproduce_appelman_postpem.py --cache-dir ./cache --out-dir ./results

# 2. CONTROLLED-ACCESS (authorized mapMECFS / NIH / BioMapAI directories, repeatable):
OMP_NUM_THREADS=1 python3 reproduce.py --check all \
  --mapmecfs-dir /path/to/mapmecfs_cornell \
  --mapmecfs-dir /path/to/mapmecfs_nih \
  --mapmecfs-dir /path/to/utah_biomapai \
  --mapmecfs-dir /path/to/nih_csf_catecholamines

# Individual sub-checks (--data-dir is accepted as an alias for --mapmecfs-dir):
OMP_NUM_THREADS=1 python3 reproduce.py \
  --check appelman-postpem|xanthine-caffeine|severe-cliffs|mybpc1|fumarate|seahorse|csf-catecholamines|dual-dilution \
  --mapmecfs-dir /path/to/authorized_dir [--exclude-id <outlier_id>]
```

---

## Part 1 — 100% Public Live-Verified Replication: Appelman 2024 Post-PEM Skeletal Muscle & Whole-Blood Lockstep (`--public-only`)

**Upstream public source:** Appelman et al., *Nature Communications* 15, 17 (2024) (`10.1038/s41467-023-44432-3`), `41467_2023_44432_MOESM4_ESM.xlsx` (`SHA-256: 726be4203131dad4848f7b7aef9bd3d038ad4c21d5ea55a022480a7de2d492db`; `N = 46`: `25` Long COVID with PEM vs `21` Healthy Controls).

### 1.1 Post-PEM Skeletal Muscle & Whole-Blood Shifts (`Sex + BMI` HC3 OLS, SD Units)

| Compartment & Feature | `n` (LC/HC DiD) | Baseline Pre `β_SD` (`p`) | 1d Post-PEM `β_SD` (`p`) | Post-PEM DiD `β_SD` (`p`) |
|---|---:|---:|---:|---:|
| **Muscle Histology `SDH`** | `23/21` | `+0.202` (`0.454`) | **`-0.825` (`0.0042`)** | **`-0.802` (`0.0045`)** |
| **Muscle `FAD`** | `24/17` | **`-0.623` (`0.0325`)** | **`-0.846` (`0.0022`)** | `-0.505` (`0.105`) |
| **Muscle `Citric acid`** | `24/17` | **`-0.939` (`0.0025`)** | **`-0.854` (`0.0021`)** | `-0.013` (`0.968`) |
| **Muscle `Alpha-Ketoglutarate`** | `24/17` | **`-0.776` (`0.0133`)** | **`-0.759` (`0.0136`)** | `+0.169` (`0.619`) |
| **Muscle `Succinate / aKG`** | `24/17` | **`+0.778` (`0.0129`)** | **`+0.698` (`0.0199`)** | `-0.290` (`0.374`) |
| **Muscle `S-adenosyl methionine (SAM)`** | `24/17` | **`-0.773` (`0.0085`)** | **`-0.701` (`0.0180`)** | `-0.155` (`0.653`) |
| **Muscle `Methionine`** | `24/17` | `+0.117` (`0.728`) | `-0.530` (`0.0788`) | **`-0.626` (`0.0472`)** |
| **Muscle `Glycine` / `Phosphoserine` / `Aspartate`** | `24/17` | **`-0.754` (`0.0118`)** / `-0.042` / `-0.359` | `-0.338` / **`-0.607` (`0.0369`)** / **`-0.732` (`0.0065`)** | `+0.034` / `-0.462` / `-0.395` |
| **Muscle `Uric acid`** *(purine pool)* | `24/17` | `-0.441` (`0.198`) | **`-0.676` (`0.0480`)** | `-0.584` (`0.0594`) |
| **Muscle `FAICAR`** *(de novo purine / `ATIC`)* | `24/17` | `-0.290` (`0.391`) | `-0.625` (`0.0582`) | **`-0.731` (`0.0328`)** |
| **Whole Blood `Allantoin`** | `25/21` | `-0.459` (`0.129`) | `+0.404` (`0.180`) | **`+0.600` (`0.0497`)** |
| **Whole Blood `2-PY`** *(`1-MNA` downstream)* | `25/21` | `+0.386` (`0.249`) | `-0.311` (`0.325`) | **`-0.618` (`0.0464`)** |
| **Whole Blood `Lactate / Pyruvate`** | `25/21` | **`+1.060` (`<1e-4`)** | **`+0.811` (`0.0031`)** | **`-0.660` (`0.0398`)** |

### 1.2 Within-LC Post-PEM Lockstep & Honest Blood-Purine Disaggregation (`Sex + BMI + PeakPower` Adjusted)

Inside Long COVID patients (`n = 22–24`), intramuscular flavin (`FAD`), `NAD+`, one-carbon/glutathione (`SAM + Met + Gly + Ser + 2-AB + GSH`), and adenylate energy charge (`ATP/AMP`) move in tight **both parametric and rank-robust** lockstep 1 day after maximal exertion:

| Stage & Axis Pair | `n` | Pearson `r` (`p`) | Spearman `ρ` (`p`) | Robustness Note |
|---|---:|---:|---:|---|
| **`ΔMuscle_FAD` ↔ `ΔMuscle_NAD+`** | `24` | **`+0.9386` (`<0.0001`)** | **`+0.7600` (`<0.0001`)** | Rank-robust intramuscular lockstep |
| **`ΔMuscle_OneCarbon` ↔ `ΔMuscle_NAD+`** | `24` | **`+0.8854` (`<0.0001`)** | **`+0.7209` (`0.0001`)** | Rank-robust intramuscular lockstep |
| **`ΔMuscle_FAD` ↔ `ΔMuscle_OneCarbon`** | `24` | **`+0.8237` (`<0.0001`)** | **`+0.5513` (`0.0052`)** | Rank-robust intramuscular lockstep |
| **`ΔMuscle_FAD` ↔ `ΔMuscle_ATP/AMP`** *(1d post-PEM)* | `24` | **`+0.6114` (`0.0015`)** *(`+0.6671`)* | **`+0.4209` (`0.0406`)** *(`+0.5522`)* | Rank-robust energy-charge coupling |
| **`ΔBlood_Xanthine+Allantoin` ↔ `VO2max`** | `22` | **`-0.4555` (`0.0332`)** | **`-0.4591` (`0.0316`)** | Driven by `ΔBlood_Allantoin` (`r=-0.536, ρ=-0.432`); `ΔBlood_Xanthine` alone `r=-0.238 (p=0.286)` |
| **`ΔBlood_Xanthine+Allantoin` ↔ `ΔMuscle_ATP/AMP`** | `24` | **`-0.5148` (`0.0100`)** | **`-0.4417` (`0.0307`)** | **Directly replicated by `ΔBlood_Xanthine` alone (`r=-0.594, p=0.0022; ρ=-0.501, p=0.0127`)** |
| **`ΔBlood_Xanthine+Allantoin` ↔ `ΔMuscle_SAM`** | `24` | **`-0.6349` (`0.0009`)** | **`-0.5400` (`0.0065`)** | **Directly replicated by `ΔBlood_Xanthine` alone (`r=-0.660, p=0.0005; ρ=-0.404, p=0.0506`)** |
| **`1dPostPEM Blood_Xan+Allant` ↔ `Muscle_Succ/aKG`** | `24` | **`+0.4414` (`0.0308`)** | **`+0.4322` (`0.0349`)** | Rank-robust SDH bottleneck coupling |
| **`1dPostPEM Blood_Xan+Allant` ↔ `Muscle_FAD` / `NAD+`** | `24` | `-0.6069` (`0.0017`) / `-0.6292` (`0.0010`) | `-0.3226` (`0.124`) / `-0.3809` (`0.066`) | **Leverage caveat:** `ΔBlood_Xanthine` vs `FAD` collapses in Spearman (`ρ=+0.005, p=0.981`) |

> **Cross-disease boundary:** Appelman 2024 studied **Long COVID (PASC)** single-day CPET with paired muscle biopsies and whole blood (not ME/CFS 2-day CPET plasma). It provides convergent mechanistic evidence for post-exertional purine efflux coupled to intramuscular `ATP/AMP` and `SAM` depletion alongside an `FAD–NAD+–One-Carbon` collapse, rather than a direct clinical replication of ME/CFS Day-2 $\text{VO}_2\text{ peak}$ drop.

### 1.3 Extended Amsterdam UMC Post-PEM Audit: 1-Week Blood (`FAICAR` / `GPC` / `DHAP`) & Step-Adjusted Muscle `SDH`
- **24h Post-CPET Muscle (`116` metabolites, `N = 24` LC vs `17` HC):** Although `20 / 116` metabolites rise within HC at `q < 0.05` versus `0 / 116` within LC, formal paired `Dx × Time` DiD yields **`0 / 116` `BH-FDR` survivors (`min q = 0.741`)**. Adjusting baseline muscle metabolites for Week-1 objective daily steps (`4,352` LC vs `6,960` HC, `p = 0.0026`) preserves **`Hydroxyphenyllactic acid` (`q = 0.020`, step-adj `p = 0.036`)** and **`Citric acid` (`step-adj p = 0.010`)**, while baseline `SAM` attenuates (`p = 0.267`).
- **Muscle Respirometry (`N = 42–44` pairs, ordinary OLS `log2` scale):** Paired **`SDH`** diverges 24h post-CPET (**`DiD = -0.339 log2 [-0.580, -0.097], p = 0.0071`**, `MWU p = 0.0097`, retaining `80%` [`-0.271`] with steps; consistent with the Sex+BMI SD-unit `-0.802 SD, p = 0.0045` in Table 1.1), whereas **`OXPHOS`** drops in both groups (`DiD = -0.101, p = 0.464`).
- **1-Week Post-PEM Whole Blood (`83` metabolites, `N = 25` LC vs `21` HC):** While 24h blood shows `0 / 83` `BH-FDR` hits (`min q = 0.895`), **1-week post-PEM blood yields `3 / 83` `BH-FDR < 0.05` DiD shifts surviving step-count adjustment**: **`FAICAR`** (`+0.343 log2, p = 1.3e-5, q = 0.0011`, step-adj `p = 9.7e-5`), **`Glycerophosphocholine` (`GPC`)** (`+0.479, q = 0.027`, step-adj `p = 0.010`), and **`Dihydroxyacetone-P` (`DHAP`)** (`-1.037, q = 0.027`, step-adj `-1.585, p = 3.1e-4`).

---

## Part 2 — Controlled-Access Cornell Overnight `ΔXanthine` Audit: Caffeine Independence, Site-by-Site Consistency, Held-Out-Clinic MSE, & Mandatory Caveats

### 2.1 Endogenous Purine Spillover vs Dietary Caffeine (`reproduce.py --check xanthine-caffeine`)

In Cornell 2-day CPET overnight plasma (`D2-PRE − D1-PRE`, `N = 102`: `58` ME/CFS, `44` HC; `xanthine` detected in **`100.0%`** of draws at both mornings):
- **Zero caffeine variance explained:** Regressing overnight `ΔXanthine` on **all 15** Metabolon `Xanthine Metabolism` methylxanthine changes simultaneously in ME/CFS yields **`Adj-R² = -0.053` (`F p = 0.662`; `ΔXanthine` vs `ΔCaffeine r = -0.0256, p = 0.849`)**.
- **Endogenous purine & acute muscle release coupling:** In ME/CFS, `ΔXanthine` tracks `Δhypoxanthine` (`r = +0.470, ρ = +0.562, p = 0.0002`), `ΔN2,N2-dimethylguanosine` (`r = +0.409, p = 0.0015`), `Δinosine` (`r = +0.362, p = 0.0053`), `ΔAMP` (`r = +0.274, p = 0.0378`), baseline disability (`SF-36 PF r = -0.322, p = 0.0137`), and Day-1 acute SomaScan skeletal muscle proteins (`CKM r = +0.338, p = 0.011`; `MYBPC1 r = +0.318, p = 0.017`; `MB r = +0.282, p = 0.035`; all null in HC).

### 2.2 Aggregate S7 Site-by-Site Consistency (`Site 1 / 2 / 3`) & Leave-One-Site-Out Held-Out-Clinic MSE Reduction *(Contextual Cross-Cohort Summary)*

*Scope note:* Section 2.1 (`--check xanthine-caffeine`) executes directly in `reproduce.py` using authorized Cornell Metabolon, SomaScan, demographics, and actigraphy files. Section 2.2 summarizes contextual aggregate S7 projections that additionally require the published Cornell proteomics Table S7 workbook.

Using published Cornell proteomics Table S7 aggregate regression moments intersected with molecular covariance projectors (**no individual clinical CPET records loaded or reconstructed**), we audited `ΔXanthine` head-to-head against baseline clinical models (`Day-1 + BMI + Bell + SF-36 PF`, `Bell + PCS`, and fixed `SimpleChange`) and against the earlier 3-metabolite rank-distance score `D` (`10-undecenoate`, `adipoylcarnitine`, `3-methylglutarylcarnitine (2)`):

| Evaluation (ME/CFS `Day-2 VO2peak \| Day-1`) | Full Xanthine (`n = 58`, `dim = 52`) | Exact `D`-Overlap (`n = 52`, `dim = 46`): `ΔXanthine` | Exact `D`-Overlap (`n = 52`, `dim = 46`): Score `D` |
|---|---:|---:|---:|
| **Day-1 Specificity (`Day-1 VO2peak \| BMI`)** | **`r = -0.0155` (`p_HC3 = 0.929`)** | **`r = +0.0383` (`p_HC3 = 0.838`)** | `r = +0.0037` (`p_HC3 = 0.983`) |
| **All Sites (`Day-1 + BMI`)** | **`r = -0.5234` (`p_OLS = 8.1e-5`, `p_HC3 = 0.0055`, `eff = 4.78`)** | **`r = -0.5760` (`p_OLS = 3.5e-5`, `q = 0.020`, `p_HC3 = 0.0051`, `eff = 4.70`)** | `r = -0.4924` (`p_OLS = 0.00059`, `p_HC3 = 0.0180`, `eff = 4.30`) |
| **All Sites (`Day-1 + BMI + Bell + SF-36 PF`)** | **`r = -0.4574` (`p_OLS = 0.0010`, `p_HC3 = 0.0169`, `eff = 5.75`)** | **`r = -0.5154` (`p_OLS = 0.00041`, `p_HC3 = 0.0146`, `eff = 5.36`)** | `r = -0.5050` (`p_OLS = 0.00055`, `p_HC3 = 0.0206`, `eff = 4.88`) |
| **All Sites (`Day-1 + BMI + Bell + PCS`)** | **`r = -0.5138` (`p_OLS = 0.00016`, `p_HC3 = 0.0074`)** | **`r = -0.5585` (`p_OLS = 0.00010`, `p_HC3 = 0.0072`)** | `r = -0.4735` (`p_OLS = 0.00134`, `p_HC3 = 0.0241`) |
| **Site 1 Only (`Day-1 + BMI`)** | `n=24 (df=17)`: **`-0.6369` (`p=0.0034`)** | `n=22 (df=15)`: **`-0.7248` (`p=0.0010`)** | `-0.6012` (`p=0.0107`) |
| **Site 2 Only (`Day-1 + BMI`)** | `n=22 (df=16)`: **`-0.4228` (`p=0.0804`)** | `n=19 (df=13)`: **`-0.3400` (`p=0.215`)** | `-0.3166` (`p=0.250`) |
| **Site 3 Only (`Day-1 + BMI`)** | `n=12 (df=6)`: **`-0.6173` (`p=0.1030`)** *(VAT `-0.658`)* | `n=11 (df=5)`: **`-0.7297` (`p=0.0627`)** *(VAT `-0.755, p=0.050`)* | `-0.7685` (`p=0.0435`) |
| **Held-Out-Clinic MSE vs `Base (Day-1 + BMI)`** | **`-24.0%`** raw (`p_rot = 7.0e-5`) / **`-24.6%`** tr (`p_rot = 5.0e-5`, **`3/3` clinics**) | **`-29.4%`** raw (`p_rot = 5.0e-5`) / **`-29.9%`** tr (`p_rot = 4.0e-5`, **`3/3` clinics**) | `-19.5%` (`3/3`, `p_rot = 0.00145`) |
| **Held-Out-Clinic MSE vs `Clinical (Bell + PF + Day-1)`** | **`-14.5%`** raw (`p_rot = 0.00176`, `+20.8%` vs fixed) / **`-14.9%`** tr (`p_rot = 0.00155`, `+21.2%` vs fixed, **`3/3`**) | **`-22.4%`** raw (`p_rot = 0.00052`, `+23.3%` vs fixed) / **`-22.8%`** tr (`p_rot = 0.00043`, `+23.7%` vs fixed, **`3/3`**) | `-15.7%` (`3/3`, `p_rot = 0.00442`; `+16.7%` vs fixed) |
| **Held-Out-Clinic MSE vs `Clinical (Bell + PCS + Day-1)`** | **`-16.1%`** raw (`2/3`: S2 `-5.7%`, `p_rot = 0.00278`) / **`-16.7%`** tr (`2/3`: S2 `-5.5%`, `p_rot = 0.00236`) | **`-24.5%`** raw (`p_rot = 0.00031`, `+20.4%` vs fixed) / **`-25.0%`** tr (`p_rot = 0.00029`, `+20.9%` vs fixed, **`3/3`**) | `-15.3%` (`3/3`, `p_rot = 0.00593`; `+10.7%` vs fixed) |
| **ME vs HC Heterogeneity (`Day-1 + BMI`)** | `r_HC = +0.2787` (`p_HC3 = 0.273`): **`p_het = 0.000144`** | `r_HC = +0.2787`: **`p_het = 5.9e-5`** | `r_HC = -0.0169`: `p_het = 0.026` |

- **Orthogonal joint predictive gain (`n = 52`):** Adding raw `ΔXanthine` on top of `Clinical (Bell + PF) + D` reduces held-out-clinic MSE by an **additional `-30.2%` (`3/3` clinics better)**, reaching **`-41.1%` total MSE reduction (`p_rot = 1.0e-5` across `100,000` rotations)**.
- **Direct simultaneous confounder survival:** Directly adjusting inside S7 for `MXC_PC1–5 + Day-1 CKM/MB + Platelets + Hemolysis` retains `r = -0.5083 (p_OLS = 0.0008, p_HC3 = 0.0047, LOSO MSE -30.5%, 3/3)` in `n = 56` and `r = -0.6170 (p_HC3 = 0.0015, LOSO MSE -46.1%, 3/3)` in `n = 50`; adding `Bell + PF` retains `r = -0.4553 (p_HC3 = 0.0174)` in `n = 56` and `r = -0.5764 (p_HC3 = 0.0060)` in `n = 50`.

### 2.3 Mandatory Methodological Caveats & Boundaries (Read Before Interpreting!)

1. **Indirect aggregate projection — zero host-linked exercise records:** All S7 `VO2peak` and held-out-clinic MSE results derive from published aggregate protein regressions intersected with molecular covariance matrices (`dim = 46` / `52`); no individual subject-level exercise performance values were accessed or reconstructed, and held-out clinic errors remove clinic-specific means (testing within-clinic ranking rather than uncalibrated single-patient prediction).
2. **No case-vs-control overnight group mean shift (`P = 0.169`):** Mean overnight `ΔXanthine` in ME/CFS (`-0.0091 log2`) is near zero and does not separate cases from controls (`HC -0.0734`, Age+Sex+BMI+Site HC3 `beta = +0.1064, p = 0.1687`); the signal is strictly a **within-patient response-heterogeneity marker** (with an opposite positive sign in controls, `r_HC = +0.279`, `Day-1 VO2peak r_HC = +0.466, p = 0.004`).
3. **Null outpatient post-CPET wrist actigraphy:** Overnight `ΔXanthine` does **not** predict post-CPET Days 1–3 home wrist activity change (`n = 38` exact-`D` overlap: `ρ = +0.0756, p = 0.652`; `n = 43` all-xanthine ME: `ρ = +0.0285, p = 0.856`) and has not yet been linked to post-CPET symptom-duration diaries.
4. **HC3 leverage concentration & over-adjustment bounds:** While `ΔXanthine` is negative in `3/3` sites and survives `Drop-Top-3` (`r = -0.429, p = 0.0046`) and `Drop-Top-5` (`r = -0.364, p = 0.021`), its HC3 variance is concentrated (`eff = 4.70–4.78` in `Day-1 + BMI`, widening `p` from `3.5e-5` OLS to `0.0051` HC3). Dropping Site 1 (`Sites 2+3` only) keeps OLS negative (`r = -0.483, p = 0.0079`) but yields non-significant HC3 (`p_HC3 = 0.077` in `n = 34`, `0.110` in `n = 30`). Pre-residualizing `ΔXanthine` simultaneously on all 24 variables (`5` demo + `15` individual methylxanthines + `CKM/MB/Plat/Hemo`) plus `Bell + PF` in `n = 56` attenuates to `r = -0.277 (p_OLS = 0.059, p_HC3 = 0.092)` (staying `r = -0.373, p_HC3 = 0.0405` in `n = 50`).
5. **Allopurinol / febuxostat monotherapy NOT supported:** Human skeletal muscle barely expresses `XDH` (`0.027 CPM`), serum urate / `XDH` / `SLC2A9` / `ABCG2` / `AMPD1` Mendelian randomization is cleanly null (`urate OR = 0.992, p = 0.785`), and high-dose allopurinol failed exercise capacity in EXACT-HF. `ΔXanthine` is a candidate **pharmacodynamic biomarker**, not an indication for xanthine-oxidase-inhibitor monotherapy.

**Clinical Reinforcement of the Orthogonal Two-Axis Model (Cornell Matched-Pairs Recovery & Baseline-Reference Boundary):** Consistent with the genetic and NIH donor-level orthogonality between central effort/symptom gating and peripheral aerobic capacity ([`../striatal-eccentric-msn-genetics/`](../striatal-eccentric-msn-genetics/)), paired clinical CPET analyses (cf. Keller *et al.* 2024; Moore *et al.* 2023) show that among sex/age/fitness-matched Cornell pairs where the ME/CFS patient equaled or exceeded their control's Day-1 `VO2peak/kg`, **`18 / 20` patients versus `0 / 20` controls took `> 1 week` to recover** (`25 / 27` pairs still took longer even when cycling no longer and reaching no higher peak power on either day). Moreover, Day-2 `VO2peak | Day-1` is essentially orthogonal to later concurrent symptom increases (`r = -0.061`, `n = 62`; matching our null outpatient wrist-actigraphy check `ρ = +0.076` above), and Day-8 PEM worsening depends sharply on baseline reference choice (`33 / 72` worse by `>= 2` points relative to rested pre-CPET baseline vs `2 / 72` relative to earlier ordinary home baseline), underscoring the need for dual baselines (`home + rested pretest`) alongside objective activity monitoring in future trials.

---

## Part 3 — Resting Severe-State Metabolomics (`SF-36 PF <= 15`), Continuous Disability Gradient, & Null PDH-Congestion / MR Checks

Controlled-access Utah checks run directly via `reproduce.py --check severe-cliffs` (Utah BioMapAI `N = 215` TP1: `136` ME [`14` with `PF <= 15`, `78` with `PF >= 30`], `79` HC). Cross-cohort replication across four resting cohorts (`n = 250`) and Mendelian randomization checks below **downgrade** an earlier "severe PDH congestion cliff" and trimetazidine-stratification interpretation to a **modest downstream continuous disability gradient**:

| Finding | Calibrated Cross-Cohort Quantitative Evidence | Key Caveats & Cross-Cohort Recalibration |
|---|---|---|
| **Modest Continuous Resting Lactate & Pyruvate Disability Gradient (NOT a Reproducible Discrete PDH Cliff)** | In Utah `PF <= 15` (`n = 14`), resting **lactate (`+0.93 SD`, `#1/957`, family-wise `p = 0.046`)** and **pyruvate (`+0.76 SD`)** are higher. **However, the discrete step does NOT repeat in Cornell (`PF <= 15` vs `>= 30`: lactate `-0.16 SD [-0.67, +0.34]`, pyruvate `+0.22 SD [-0.52, +0.97]`) and reverses within Utah patients.** Across 4 cohorts (`n = 250`), what repeats is only a **modest continuous resting disability gradient (`r ≈ -0.21 / -0.22, p = 0.001`; pooled non-Utah rank correlation `-0.17 / -0.19`, one-sided `p = 0.046 / 0.030`)**. | **No PDH-congestion mechanism supported:** pooled across 4 cohorts, **alanine does not shift (`-0.04`)**, the **lactate/pyruvate ratio does not shift**, the gradient is **unrelated to insulin resistance**, and **germline Mendelian randomization is null (`pooled z = +0.93 / +1.13`, loci concordant at chance)** — reading as a modest downstream correlate of disability rather than an upstream PDH block. |
| **Modest Continuous One-Carbon / Amino-Acid & `1-MNA` Disability Correlates** | In Utah (`reproduce.py --check severe-cliffs`), `1-Methylnicotinamide` (`-0.759 SD, p = 0.00063`, surviving 7 wasting/BMI/renal/drug covariates `p = 0.014`), `2-Aminobutyrate`, `Methionine`, `Glycine`, and `Spermidine` are lower at low `PF`. Outside Utah, glycine/serine/threonine/cysteine together are modestly lower in more disabled patients (`pooled +0.16, p = 0.013`), and the other candidate severe metabolites have the same direction but small effects (`pooled +0.05 to +0.26`, with methionine sulfoxide passing correction). | All candidate metabolite MRs are germline NULL (`min FDR = 0.289`) — confirming non-causal / acquired correlates. Earlier tiny-cell Utah stratification splits (`0/14`, `11/14`) and trimetazidine safety claims were removed as unsupported outside Utah (`ACAA2` independently has zero ME/CFS genetic/MR support: `Sidak p = 0.795`, eQTL/pQTL `p >= 0.093`). |
| **NIH Clinical Ferritin → Muscle Transcriptional Correlate** | Across NIH `GSE245661` (`n = 25`), lower serum ferritin tracks higher skeletal muscle **`TFRC` (`ρ = -0.651, p = 0.0004`)**, **`PDK1` (`-0.583, p = 0.0022`)**, **`SHMT2` (`-0.458, p = 0.0215`)**, **`NMRK2` (`-0.458, p = 0.0215`)**, **`GCLC` (`-0.427, p = 0.0334`)**, and **`ACO2` (`-0.423, p = 0.0354`)**. | Small biopsy sample size (`n = 25`); observational cross-sectional correlation only. |

---

## Part 4 — Original Controlled-Access Dynamic CPET & CSF Checks (`mybpc1`, `fumarate`, `seahorse`, `csf-catecholamines`, `dual-dilution`)

### Required Controlled-Access Datasets

Pass one or more local directories via `--mapmecfs-dir` (or `--data-dir`, searched recursively by exact filename):

| Upstream Portal / Study | Required Files | Checks Using Them |
|---|---|---|
| **Appelman et al. 2024 (*Nat Commun*, Public)** | *Auto-downloaded (`41467_2023_44432_MOESM4_ESM.xlsx`)* | `--public-only`, `appelman-postpem` |
| **Cornell 2-day CPET (`mapMECFS`, NIH/NINDS `U24NS105535`)** | `somalogic_fully_normalized_assay_data_export_for_rti.tsv`, `somalogic_fully_normalized_phenotype_export_for_rti.tsv`, `somalogic_fullynormalized_codebook.tsv`, `metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv`, `metabolon_plasma_origscale_phenotype_export_for_rti.tsv`, `demographic_detail_export_for_rti_2024_04_12.tsv.txt`, *(optional)* `mecfsphysicalactivitycounts_prepost.tsv` | `xanthine-caffeine`, `mybpc1`, `fumarate`, `dual-dilution` |
| **Utah BioMapAI (Xiong et al. 2025 *Nat Med*)** | `QC-norm Data Common wImp_Jan_06_2022.csv`, `Metadata_061523.csv`, `bhc_2025_supplement.xlsx` | `severe-cliffs` |
| **NIH Intramural PI-ME/CFS (`16-N-0058`, `mapMECFS`)** | `datafile-seahorse-mitochondrial-function_cpet.csv`, `datafile-demographics-dataset.csv` | `seahorse` |
| **Targeted HPLC CSF Catecholamines (NIH `16-N-0058`)** | `Supplementary File 1 Indiv. Data.xlsx` (sheet `Data`) | `csf-catecholamines` |

Apply for controlled access directly via **`mapMECFS`** (`https://www.mapmecfs.org`). An optional repeatable `--exclude-id <id>` flag allows reproducing sensitivity runs that omit a documented shipping/pre-analytical outlier (zero raw participant IDs are stored in code or documentation).

### Summary of Live-Verified Aggregate Results (Original 5 Checks)

| `--check` | Cohort & Sample Size (Aggregate) | Key Reproduced Statistics |
|---|---|---|
| `mybpc1` | Cornell paired `D1-PRE → D2-PRE` (`N = 124`: `75 ME / 49 HC` excluding 1 flagged outlier) | SomaScan `7648-9` (`MYBPC1`, Dilution `20.0`, `ColCheck=PASS`): raw 24h mean delta `HC +0.1234` vs `ME -0.0471`. ANCOVA `M1 Base` `β = -0.2091, t = -4.04, p = 9.516e-05, WC3_p = 0.00220`; `M2 +TubeQC` `β = -0.2169, p = 6.353e-05, WC3_p = 0.00201`; `M3 +TubeQC+GlobalMed` `β = -0.2255, t = -4.31, p = 3.670e-05, perm10k = 0.0002, WC3_p = 0.00058`; `M4 +TubeQC+Δ15m Lac+Suc` (`N = 93`) `β = -0.2181, t = -3.04, p = 3.261e-03, WC3_p = 0.03498`. Negative in **5/5** sex & site strata (`F p=0.0087`, `M p=0.0202`, `Site 1 p=0.0029`, `Site 2 p=0.0411`, `Site 3 p=0.0413`). |
| `fumarate` | Cornell Metabolon HD4 (`N = 93`: `53 ME / 40 HC` excluding 1 flagged outlier) | **Repeat `D2-POST \| D1-POST` (`~24.5h`, 15–20 min post-CPET2):** raw delta `HC +0.0045` vs `ME -0.1590`; base ANCOVA `β = -0.2826, t = -3.62, p = 5.064e-04, WC3_p = 0.19846`; `+Δ15m Lac+Suc` (`N = 92`) `β = -0.3095, t = -3.74, p = 3.393e-04, perm10k = 0.0001, WC3_p = 0.06480`; `1:1 Δ15m_Lactate`-matched (`30` pairs, `n = 60`) `β = -0.3382, t = -3.34, p = 1.5378e-03`. Cumulative `D2-POST \| D1-PRE` attenuates (`p = 8.075e-03`; `1:1` matched `p = 5.898e-02`). |
| `seahorse` | NIH Intramural paired PBMC OCR (`N = 17`: `8 ME / 9 HV`) | `24h` and `48h` metrics are all null (`p ≥ 0.25`). At **`72h vs Baseline`**: `Basal` `β_z = -0.970, p = 0.0452 (perm10k = 0.0214, WC3_p = 0.2939)`, `Maximal Respiration` `β_z = -1.119, p = 0.0580 (perm10k = 0.0496, WC3_p = 0.2447)`, `ATP Production` `β_z = -0.812, p = 0.0567 (perm10k = 0.0285, WC3_p = 0.3398)`. Small-N exploratory — fails `WC-Drop-3`. |
| `csf-catecholamines` | NIH `16-N-0058` HPLC (`N = 122`: `16 PI-ME/CFS [12 drug-free]`, `34 PASC [28 drug-free]`, `32 PD`, `40 HV`) | **Drug-free `PI-ME/CFS vs HV` (OLS `Age+Sex`, `log2`):** `CSF_MHPG` `11/36, -11.9%, d = -1.20, p = 1.544e-02, FDR = 0.0404`; `CSF_DHPG` `12/40, -23.2%, d = -0.94, p = 1.286e-02, FDR = 0.0404`; `CSF_NE` `12/40, -37.0%, d = -0.76, p = 6.164e-02, FDR = 0.0986`; `CSF_DOPA` `p = 2.021e-02, FDR = 0.0404`; `CSF_DOPAC` `p = 1.107e-02, FDR = 0.0404`; `CSF_HVA` null (`p = 0.359`). Catechol-active drugs within post-viral patients (`10 vs 35–40`) strongly lower `CSF_MHPG` (`p = 7.42e-03`) and `DHPG/NE` (`p = 4.06e-03`). |
| `dual-dilution` | Cornell 4-timepoint SomaScan (`N = 109`: `66 ME / 43 HC`; `6,811 PASS`, `149` dual-dilution pairs, `6,406` strict single-probe assays) | Slopes fit **only** on HC Day-1 predict out-of-sample ME variance: **Renin (`3396-54`)** `R² = 95.75%` (`D1`), `96.52%` (`D2`), `93.70%` (`Morning`); **EPO (`5813-58`)** `R² = 73.61%` (`D1`), `77.47%` (`D2`), `67.12%` (`Morning`); **all 6,406 strict single-probe assays** `60.59% [50.5%, 67.7%]` (`D1`), `49.18% [34.2%, 61.1%]` (`D2`), `51.75% [36.3%, 63.7%]` (`Morning`). **`2,403 / 6,406`** probes exceed `R² > 50%` on both days (`209 > 90%`). Raw `ρ(REN, EPO)` collapses from `+0.852 → -0.134` (`D1`) and `+0.865 → +0.000` (`D2`) after adjustment. |

### Additional Technical Caveats (Original 5 Checks)

- **Timing correction (`fumarate`):** Cornell `D2-POST` plasma was drawn **`~24.5h` after Day 1** (`15–20 min` post-CPET2), **not** at `48h` resting recovery; repeat `D2-POST | D1-POST` fumarate fails strict `WC-Drop-3` (`p = 0.0648` with `+Lac+Suc`).
- **Unlinked CPET keys:** Cornell molecular records and clinical CPET Watts/VO2 tables use separate unlinked keys; exertion adjustment relies on biochemical Day-1 `15m` `Δlactate`/`Δsuccinate` proxies rather than direct individual mechanical work.
- **Small-sample & dual-dilution limits:** NIH PBMC Seahorse (`N = 17`) and drug-free `PI-ME/CFS` CSF catecholamines (`n = 11–12` cases) require independent replication. High dual-dilution `R²` proves strong shared variation across dilutions in Cornell plasma without uniquely separating assay handling from a shared matrix shift.

---

## Part 5 — Living Post-CPET Circulating Leukocyte Transcriptome Nulls (`Vu 2023` PBMC scRNA-seq & `GSE128078` Whole Blood) and Dynamic Angiogenic `Dx × Time` Null

- **Plain-English Takeaway:** Across donor-paired 24h post-CPET PBMC single-cell RNA-seq (`N = 58` pairs), 4-timepoint 2-day CPET whole-blood RNA-seq (`N = 25`), and 2-day CPET angiogenic plasma proteomics (`N = 119–128`), circulating blood shows **zero genome-wide or panel-wide `BH-FDR`-surviving `Dx × Time` transcriptional or angiogenic release failures** — sharpening the contrast with skeletal muscle and resting vascular/`MMP9` plasma markers:
  * **Donor-paired PBMC scRNA-seq (`Vu 2023` / `GSE214283` inside `GSE214284`, `N = 58` paired donors [`30` ME/CFS, `28` HC], `10` lineages):** Strictly donor-paired `Dx × 24h Post-CPET` pseudobulk models (adjusted for sex, age, BMI, library size, and lineage proportions; `λ_did = 0.80–1.18`) yield **`0` genome-wide `BH-FDR < 0.10` genes in any lineage** (`min q_did = 0.105` in NK to `0.9998` in `AllPBMC`), **`0 / 13` PBMC cell-proportion shifts** (`p_did >= 0.10`), and **`0 / 37` tested blood-expressed ME/CFS genetic effectors** (`518` lineage×gene tests, `min q = 0.990`; `DNAJB1` and `PRDX6` are flat at total-gene level across PBMCs, purified `CD14+` monocytes [`GSE214282`], and whole blood). Baseline lymphoid/platelet `OXPHOS_mtDNA` elevation (`+0.42 to +0.51 SD, p = 0.0045–0.014` after 10x QC) inversely tracks `Median Genes` (`rho = -0.28 to -0.40`), so differential frozen-PBMC cryorecovery fragility cannot be excluded without fresh-cell replication.
  * **Longitudinal 2-day CPET whole blood (`GSE128078`, Bouquet *et al.* 2019, `N = 25` females × Days 1/2/3/7 = `99` libraries, capturing neutrophils):** **`0 / 9,301` genes pass `BH-FDR < 0.05` at any timepoint** (`min q = 0.76–0.9998`), with no differential post-exercise leukocytosis (`all cell-score Welch p > 0.22`; unadjusted deflation `λ = 0.24–0.41` normalizes with cell-composition covariates).
  * **Dynamic 2-day CPET angiogenic proteomics (`Cornell`, `N = 119–128` paired draws, `32` ProteinBridge-validated proteins):** **`0 / 32`** pass `BH-FDR` for `Dx × Time` across all `4` contrasts (`dD1_Acute min q = 0.581`, `d24h_PEM 0.655`, `dD2_Acute 0.997`, `dd_D2_vs_D1 0.474`). Day-1 acute **`MMP9`** surges identically in ME/CFS (`+0.358 log2, p = 9.8e-5`) and HC (`+0.397 log2, p = 2.5e-5`; `Dx × Time p = 0.694`), showing intact exercise-mobilizable `MMP9` release (cellular origin of resting `MMP9` depletion remains untested). Within ME/CFS (`n = 51` with wrist actigraphy), a suggestive (non-FDR, `q = 0.095–0.116`) cluster of `6` acute Day-1 soluble endothelial receptors (`ESM1`, `FLT1`, `VEGFD`, `ACVRL1`, `ENG`, `TEK`; `rho = -0.35 to -0.42, p = 0.005–0.022`) tracks deeper post-CPET wrist-activity nadirs, requiring independent validation.
