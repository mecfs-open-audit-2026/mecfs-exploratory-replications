# Resting-Plasma Null Checks and Medication/Platelet Confound Audits

Standalone reproduction testing eight widely discussed biomarker panels directly on resting multi-cohort proteomics (four Classic ME/CFS SomaScan cohorts plus separated UK Olink 3072 Pure Long COVID, **Liew et al. 2025**, `Zenodo 14772494`) and metabolomics matrices.

**Important scope & equivalence-testing note:** These tests evaluate **average resting bulk-plasma/serum concentrations** across ambulatory cohorts. Formal **TOST equivalence testing** (`|d| < 0.25 SD`) is established only where explicitly reported below (notably SSRI-free serotonin, `29/69` soluble coagulation proteins, basal `TPSAB1`, resting cortisol/DHEA-S, and out-of-sample `6-AA`); other resting-blood markers simply show **no detectable average shift in resting bulk plasma** rather than formally proving statistical equivalence. None of these resting bulk-plasma checks test fluorescence-microscopy fibrin-amyloid microclots, acute-flare mast-cell degranulation or `TPSAB1` ddPCR for HαT, or dynamic post-exertional/local-tissue mechanisms.

## Live-Verified Resting-Baseline & Confound Results

1. **Coagulation / fibrinolysis / complement proteins:** `0/69` assayed soluble plasma markers survive `M4_Full` BH-FDR `< 0.05` & LOCO (`29/69` TOST `|d| < 0.25 SD`; `FGA`/`FGB`/`FGG`, `F2`, `VWF`, `PLG`, `SERPINE1`, `C3`, `C4A`, and UK Olink `SERPINF2` show no average resting difference; SomaScan `3024-18` cross-reacts with `LCAT`). *(Tests soluble plasma protein abundance, not microscopy microclots.)*
2. **"Mold / CIRS" panel markers:** `MMP9` moves **opposite** (`-0.541 SD, p = 1.76e-6`; UK-LC `-0.394`) to commercial elevation claims; `TGFB1` (`r_plt = +0.42`), `SERPINE1` (`+0.47`), and `VEGFA` (`+0.22`) strongly track platelet-release variance; `C4A`, `C3`, `VIP`, `POMC`, and `VWF` show no average resting difference.
3. **Intestinal-barrier / LPS-response & bile-acid markers:** Resting `LBP`, `CD14`, `FABP2`, `HP`, `TFF3`, and `FGF19` show no average elevation in Classic ME (`p = 0.47–0.93`, TOST `p = 0.020–0.088`; UK-LC `LBP`/`CD14` trend down); plasma `Citrulline` is flat across six US cohorts (`N = 688, -0.133 SD, p = 0.084`) and Bergen (`FC = 0.930, q = 0.221`).
4. **Kallikrein–kinin ("bradykinin") pathway proteins:** Resting `KNG1`, `KLKB1`, `ACE`, `ACE2`, `SERPING1`, `CPB2`, and UK-LC `F12` show no average difference (`TOST p = 0.017–0.069`).
5. **Resting basal tryptase / MCAS markers:** Resting `TPSAB1` (`-0.033 SD, TOST p = 0.032`), `TPSB2`, `KIT`, `KITLG`, `FCER1A`, `AOC1`, `HNMT`, `IL4`, `IL5`, and `CCL11` show no average resting elevation in Classic ME. *(Does not replace acute-flare tryptase or `TPSAB1` ddPCR.)*
6. **Resting steroidome:** US `Cortisol` (`-0.029 SD, TOST p = 0.023`; steroid-free `-0.002 SD, p = 0.983`), `Cortisone`, `Corticosterone`, `DHEA-S` (`TOST p = 0.005`), and `Pregnenolone sulfate` (`TOST p = 0.007`) show no resting depletion; Bergen shows *higher* cortisol (`FC = 1.703, q = 0.003`).
7. **Peripheral serotonin confounding (Wong et al., *Cell* 2023):** LC-MS SERT-SSRI/SNRIs drop plasma serotonin `68%–91%` (`FE = -1.628 SD, p = 2.04e-14`), and paired `PF4`/`PPBP` explains `23.0%` of SSRI-free variance in Cornell (`rho = +0.479`). SSRI-free Classic ME vs. HC is TOST-null (`k = 4, N = 382, +0.012 SD, TOST p = 0.0127`; Bergen `FC = 1.103, p = 0.719`).
8. **Out-of-sample Category-I / II / III amino acids (Fluge & Mella 2016):** Excluding Bergen, female `Cat-I 7-AA` (`+0.100 SD`) and `6-AA` (`+0.054 SD, TOST p = 0.0183`) across six US cohorts (`N = 420`) show no depletion, concordant with an independent four-cohort female check (`204` ME / `121` HC: `Cat-I +0.07 SD`, `Cat-II -0.07 SD [-0.31, +0.17]`, `Cat-III +0.17 SD [-0.08, +0.41]`). *Sampling caveat:* Fluge & Mella (2016) assayed **non-fasting serum**, whereas the US replication cohorts primarily profile **fasting/mixed plasma** — a matrix and prandial-state difference that could mask feeding-dependent amino-acid shifts.

**Cross-Cohort Resting-Omics Transfer Boundary:** Consistent with these null resting-plasma panel checks, zero-shot resting plasma proteomics transfer across independent continents collapses (`Bergen ↔ Cornell` SomaScan `AUC = 0.48–0.55`, despite high within-cohort CV), and `0 / 13` Utah longitudinal clinical outcomes beat baseline clinical predictors (`Y_tp1 + age + sex`) when adding resting omics. By contrast, strictly endogenous resting plasma metabolomics (all xenobiotics/drugs excluded) transfers modestly (`Utah → Cornell` `L2 Ridge AUC = 0.734`, `perm p = 0.0001`), provided external re-users use JCI Insight's 2023 corrected Cornell supplement rather than archived sheets with shifted compound labels.

## Data Access & Usage

Controlled-access data are not redistributed. Obtain authorized files from **mapMECFS** (NIH/NINDS `U24NS105535`, RTI International), **BioMapAI**, **Metabolomics Workbench** (`ST002000–ST002003`, `ST000450`), **Hoel et al. 2021/2026**, and **Liew et al. 2025** (`Zenodo 14772494`).

```bash
python reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```
