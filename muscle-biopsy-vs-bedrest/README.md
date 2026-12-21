# Skeletal Muscle Biopsy vs 60-Day Bed Rest & Post-PEM Audit (100% Public)

**Attribution & specific add:** All human skeletal muscle biopsy cohorts and primary histological, respirometry, and metabolomics measurements come from **Charlton & Wüst et al. (*Nat Commun* 2026)** and **Appelman & Wüst et al. (*Nat Commun* 2024)** (plus **Walitt et al., 2024** and **Aschman et al., 2023** for optional RNA-seq). Our specific add is **quantitative side-by-side difference-in-differences (DiD) calibration against 60-day healthy AGBRESA bed rest** — leading with **capillaries per fibre (`CF`)** to avoid fibre-atrophy confounding and day-55 capillary-density geometric inconsistency, alongside daily-step adjustment, secondary capillary-density (`CD`) checks, paired post-CPET metabolomics/respirometry checks, and cross-cohort bed-rest RNA-seq negative controls (`GSR`/`NQO1` vs `MT-13`).

> **Research use only — not clinical advice:** All analyses below are observational, retrospective, and hypothesis-generating for scientific research, not clinical or medical advice. Sample sizes in human muscle biopsy cohorts are small (`n = 8–30` per arm), `Appelman & Wüst (2024)` and `Aschman et al. (2023)` profile **Long COVID PEM+** rather than classic ME/CFS, and `AGBRESA` pools `16/24` artificial-gravity participants with `8/24` pure bed-rest controls (bounded conservatively below via the `Adv-n8` subset).

## Public Data Sources

- **Charlton & Wüst et al. (*Nat Commun* 2026):** DOI [`10.1038/s41467-026-75725-y`](https://doi.org/10.1038/s41467-026-75725-y) | `PMC13518852` | Zenodo [`10.5281/zenodo.20642303`](https://doi.org/10.5281/zenodo.20642303) | GitHub `bcn95/LC_ME_CFS_BED_REST` (`Manuscript_data_clean_anonymized_030726_clean.xlsx`).
- **Appelman & Wüst et al. (*Nat Commun* 15, 17, 2024):** DOI [`10.1038/s41467-023-44432-3`](https://doi.org/10.1038/s41467-023-44432-3) (`41467_2023_44432_MOESM4_ESM.xlsx` / `appelman2024_MOESM4.xlsx`).
- **Optional public RNA-seq (`--rnaseq-dir` / `--adipose-dir`):**
  - Walitt et al. (*Nat Commun* 2024), NCBI GEO `GSE245661` (vastus lateralis bulk RNA-seq DE tables; no participant IDs are read or printed).
  - Aschman et al. (*Acta Neuropathol Commun* 2023), DOI [`10.1186/s40478-023-01662-2`](https://doi.org/10.1186/s40478-023-01662-2) | `PMC10704838` (Long COVID `PCS vs HDC` and `PCS vs 2BA` disuse controls).
  - Six public GEO healthy bed-rest/immobilization series: `GSE113165` (5d), `GSE224900` (5d placebo), `GSE211204` (10d ULLS), `GSE310858` (20d HDBR VL), `GSE186045` (35d HDBR), `GSE310344` (repeated disuse).
  - RECOVER subcutaneous adipose bulk RNA-seq: NCBI GEO `GSE351443` (`n = 8` Long COVID vs `10` indeterminate; auto-downloadable with `--download`).

## Key Reproduced Results

### 1. Charlton & Wüst (2026) — Within-Lab DiD vs 60-Day Bed Rest (`AGBRESA`)
- **Primary unbiased measure — Capillaries per fibre (`CF`, `n = 23/30/17`):** Because capillary density (`CD`) rises artificially when fibres shrink (60-day bed rest shrinks fibre cross-sectional area `FCSA` by `~38%`) and the bed-rest day-55 `CD` column is internally inconsistent (`median CD × FCSA / CF = 0.74` at `HDT55` vs `0.89–0.97` across `BDC`/`CON`/`ME`/`LC` — with `CF -4%` and `FCSA -38%`, density would rise `~56%`, not `+19.8%`), **capillaries per fibre (`CF`)** is the primary unbiased measure:
  - **ME/CFS vs controls:** **`-31.3%`** (`log-ratio -31.31%`, arithmetic `-31.24%`), versus 60-day bed rest **`-3.6%`** (`log-ratio -3.56%`, arithmetic `-4.38%`), yielding a within-lab log-ratio **DiD = `-28.8%` (`z = -3.49, p = 0.0005` [`4.77e-04` normal; `8.86e-04` Welch-df])** (`50/50` sex-standardized **`-28.34%`**, `Type I CF` DiD **`-36.78%, p = 2.09e-04`**, `Type II CF` DiD **`-31.49%, p = 4.30e-03`**).
  - **Daily-step adjustment (`n = 45` ME+CON with steps):** Adjusting `log(CF)` for `log(Steps) + Sex` retains **`68.0%`** of the ME/CFS deficit (**`-23.6%`, `p = 2.68e-03`** vs `-32.7%` sex-adjusted alone), and within ME/CFS patients (`n = 23`), capillaries per fibre track daily steps (**`Spearman ρ = +0.50 [0.496], p = 0.0161`**).
  - **Long COVID matches bed rest per fibre (`p = 0.52`):** Once fibre atrophy is accounted for, Long COVID **`CF`** does **not** differ from 60-day bed rest (**`DiD = -5.98%, p = 0.524`**; `TypeI_CF p = 0.385`, `TypeII_CF p = 0.663`, `Oxphos p = 0.978`, `N_linked p = 0.325`, `S_linked p = 0.309`, `VO2_rel p = 0.491`). The apparent Long COVID `CD` DiD (`-17.02%, p = 7.93e-03`) reflects the bed-rest arm's fibre shrinkage rather than a per-fibre capillary loss.
  - *Symptom-link caveat:* In the 2026 workbook, patients with fewer capillaries per fibre show higher PEM scores (`r = -0.35`, `n = 47`), but the same Long COVID patients show no association on two fatigue scales and no prediction of provoked worsening, so a causal symptom link is not established.
- **Secondary / sensitivity — Capillary density (`CD`, `n = 24/30/17`, atrophy- & day-55-geometry-confounded):** ME vs CON `-19.73%`, 60d BR `+19.76%`, log-ratio DiD `-32.15%` (`p = 3.632e-07`; Female `-33.13%`, Male `-30.16%`; conservative `Adv-n8` `-20.88%`); complete-case `log(CD)` adjusted for `log(FCSA) + %Type I` (`ME=19, CON=29, paired BR=10`): `-13.00%` (`cluster p = 4.296e-02`; `+Sex -13.17%, p = 3.547e-02`). Lead with `CF` rather than `CD`.

### 2. Appelman & Wüst (2024) — Long COVID `PEM+` Muscle & Blood
- **Baseline muscle metabolites (BH-FDR across all `116` metabolites):**
  - `Hydroxyphenyllactic acid` (`HPLA`): **`log2FC = -1.079`** (`p_Welch = 2.396e-04`, `p_MWU = 4.537e-04`, **`FDR_116 = 0.0278`**).
  - `Citric acid` (`Citrate`): **`log2FC = -0.554`** (`p_Welch = 9.601e-04`, `p_MWU = 1.498e-03`, **`FDR_116 = 0.0557`**).
  - `Taurine`: `log2FC = -0.284` (`p_Welch = 1.087e-02`, `p_MWU = 4.401e-02`, `FDR_116 = 0.1801`).
- **Baseline respirometry, amyloid, and exact paired 24h post-CPET DiD:**
  - Baseline deficits: **`ETS -31.2%` (`p = 1.055e-05`)**, **`Complex II -30.4%` (`p = 5.096e-05`)**, **`Complex I -25.8%` (`p = 2.687e-03`)**, **`Amyloid_deposit +267.8%` (`p_Welch = 2.512e-04`, `MWU p = 3.242e-04`)**.
  - **24h `OXPHOS_coupled` DiD is NULL (`-6.0%, p = 0.6865`)** because healthy controls also drop `-12.5%` (LC `-18.5%`). By contrast, **`SDH_histochem`** drops `-13.6%` in LC while rising `+9.8%` in HC (**exact DiD = `-23.4%`, `p = 4.093e-03`**).
  - Binary necrosis prevalence across all biopsies shifts from **`2/24 (8.3%)` → `9/25 (36.0%)`** in Long COVID vs **`0/21 (0.0%)` → `2/21 (9.5%)`** in HC (paired complete-case `n = 24/21` `DiD p = 0.1396`).
- **Blood Day-7 (`1-week after PEM`; BH-FDR across all `83` blood metabolites):**
  - `Cysteine`: baseline null (`-0.218, p = 0.281`); Day-7 LC-HC **`-0.624`** (`p = 0.0058`, `MWU = 0.0105`, `FDR83 = 0.1239`); paired DiD `-0.406` (`p = 0.1386`).
  - `Cystine`: baseline null (`-0.150, p = 0.489`); Day-7 LC-HC **`-0.654`** (`p = 0.0152`, `MWU = 0.0087`, `FDR83 = 0.1773`); paired DiD `-0.504` (`p = 0.0940`).
  - **Joint `(Cysteine + Cystine)` z-score:** Day-7 LC-HC **`-0.909 SD`** (`p_Welch = 0.0091`, `p_MWU = 0.0099`); paired `r(ΔCys, ΔCyst) = +0.952` (`p = 2.696e-24`, showing coordinated pool movement rather than a redox swap). Paired Day-7 DiD is `p = 0.1100`.
  - `Glycerophosphocholine` (`GPC`, exploratory): LC-only paired Day-7 `+0.232` (`p = 0.0198`, `FDR83 = 0.1027`, fails FDR); HC drops `-0.238` (`p = 0.0118`), giving paired DiD `+0.471` (`p = 0.0006`, `FDR83 = 0.0158`).

### 3. Optional Public Solid-Tissue RNA-seq (`--rnaseq-dir` / `--adipose-dir`)
- **Selective `GSR` and `NQO1` depletion vs 6-cohort bed-rest meta-Z:**
  - `GSR`: `NIH_SA = -2.94`, `NIH_SAF = -2.95`, `Asc_HDC = -2.03`, `Asc_2BA = -1.03` vs `BR6_Z = -0.85`.
  - `NQO1`: `NIH_SA = -2.85`, `NIH_SAF = -2.72`, `Asc_HDC = -2.10`, `Asc_2BA = +1.44` vs **`BR6_Z = +4.32`** (opposite sign in healthy bed rest).
- **Solid-tissue `13` `MT-*` coding genes (honest bed-rest check):** `NIH_SA` `12/13` down (`Z = -3.60, p = 3.241e-04`) and `GSE351443` adipose `12/13` down (`Z = -3.21, p = 1.337e-03`), **but healthy 20-day bed rest (`BR_GSE310858_20dVL`) also suppresses `13/13` (`Z = -5.87, p = 4.360e-09`)**, and `3` additional bed-rest cohorts trend negative (`Z = -1.03` to `-1.84`). Thus muscle `MT-13` mRNA suppression alone is not disuse-specific.

### 4. External Human Primary mtDNA Myopathy Muscle Proteomics Contrast (`PXD083307`, *Genome Med* Dec 2026)
- **Inverse remodeling vs. ME/CFS & Long COVID muscle (`PMC13846075`, `n = 8` primary mtDNA disease [`5` `m.3243`, `3` `mt-Del`] vs `10` healthy muscle controls, `1,715` DIA-MS proteins):** Primary human mtDNA myopathy displays strong compensatory **`UGP2` upregulation (`lfc = +0.654, Hedges' g = +1.38 [+0.35, +2.42], q = 0.032`)**, **`Type-I` slow-fiber shift (`MYH7 g = +1.16 [+0.15, +2.16]`, 8-protein module `+1.06 [+0.07, +2.06]`)**, **`Capillary_Endothelial` elevation (`g = +1.12 [+0.12, +2.12], p = 0.024`)**, and mitochondrial mass/Complex II hyperplasia (`SDHA g = +2.55 [+1.30, +3.80], q = 0.0027`; `Mito_Mass_TCA g = +1.36, q = 0.040`) — the **exact opposite** of ME/CFS/Long COVID skeletal muscle (`UGP2` down, Type-II shift, capillary rarefaction). In the interleaved paired 4-week oral Nicotinamide Riboside arm (`V5 vs V1`, `n = 8` pairs), single-protein FDR is null (`0/1,473`) while subunit modules confirm coordinated **`OXPHOS CII/CIII` & `Mito_Mass_TCA` gains (`+0.256 to +0.291 SD, q = 0.030–0.047`)** with zero shift in `UGP2` (`lfc = -0.015, p = 0.765`). *(Run-order caveat: healthy control runs `06811–06840` preceded patient trial runs `06848–06895`, `med_log2 p = 8.7e-6`, so cross-batch caution applies to baseline `V1 vs Controls` whereas paired `V5 vs V1` is interleaved.)*

## Limitations

- All comparisons are observational; cross-cohort synthesis cannot establish causality.
- Biopsy cohorts have small sample sizes (`n = 8–30`), and complete-case adjustment for `FCSA + %Type I` reduces paired `AGBRESA` bed-rest observations from `n = 17` to `n = 10` (reducing the unadjusted DiD magnitude from `-32.15%` to `-20.17%` before adjustment to `-13.00%`).
- `Appelman & Wüst (2024)` and `Aschman et al. (2023)` study Long COVID `PEM+`, not classic ME/CFS; findings should not be assumed interchangeable across diagnoses.
- Day-7 blood `Cysteine`, `Cystine`, and LC-only paired `GPC` do not individually survive `BH-FDR < 0.05` across all `83` blood metabolites; paired Day-7 `Cysteine`/`Cystine` DiDs are non-significant (`p = 0.094–0.139`).

## Usage

```bash
# Core 100% public histology, respirometry, and metabolomics (auto-download optional):
python reproduce.py --data-dir /path/to/public_muscle_files --download

# Full run adding optional public solid-tissue RNA-seq DE tables and GSE351443 adipose:
python reproduce.py --data-dir /path/to/public_muscle_files \
  --rnaseq-dir /path/to/public_muscle_de_tables \
  --adipose-dir /path/to/GSE351443
```
