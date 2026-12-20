# Activity-Orthogonal Proteomics, Acquired Pre-Menopausal Non-Anemic Iron Depletion (NAID), Lipids, and Organ Clocks

Cross-cohort replication, deconditioning/activity-orthogonality tests, and a decisive menopause/drug/replication/Mendelian-randomization crucible directly on raw proteomics, metabolomics, clinical lab, and GWAS matrices across US, Norwegian, Swiss, and UK cohorts.

## Live-Verified Findings

- **Activity-orthogonal `MMP9`/`ANGPT2` vs. disuse-attenuated proteins:** Across four Classic ME/CFS SomaScan cohorts and separated UK Olink 3072 Pure Long COVID (**Liew et al., *Nat Immunol* 2025**, `Zenodo 14772494`), `MMP9` (`4-ME -0.541 SD, p = 1.76e-6`; UK-LC `-0.394, p = 0.038`) and `ANGPT2` (UK-LC `-0.722, p = 6.22e-5`) are orthogonal to baseline activity and the `RTN4R`/`LEP`/`MXRA8`/`CD248` unloading axis (`r_axis = -0.018` / `-0.005`; Cornell activity attenuation `-6%`). By contrast, `COMP`, `CKM`, `MYL3`, and `RTN4R`/`LEP`/`MXRA8`/`CD248` attenuate `56%–123%` with actigraphy or track Bergen steps and are null in UK-LC (`p = 0.32–0.86`). This establishes activity orthogonality, not causal mediation.

- **Acquired Pre-Menopausal Non-Anemic Iron Depletion (NAID) — NOT a Universal/Causal ME/CFS Hepcidin Mechanism:**
  Earlier unstratified analyses flagged depressed female hepcidin (`HAMP`). Stress-testing across biochemical menopause (`FSH 3032-11`), males, mass-spec xenobiotics, paired clinical iron panels, Zurich Long COVID SomaScan 7K, and hg38-matched two-sample Mendelian Randomization resolves the mechanism cleanly — **killing** universal/causal hepcidin pathophysiology while identifying a **clinically actionable, non-drug-confounded pre-menopausal NAID endophenotype**:
  - **100% driven by biochemically pre-menopausal (`FSH`-Low) women (`78` ME / `51` HC):** `HAMP` meta **`-0.740 SD (p = 2.20e-5, I² = 0%, 4/4 ----)`** (pooled 4-cohort IPD cohort-FE **`-0.768 SD, HC3 p = 4.03e-5`**), accompanied by the full physiological NAID triad — depressed ferritin (`FTH1 -0.632 SD, HC3 p = 3.80e-4`; `FTL -0.682 SD, HC3 p = 1.92e-4`), elevated erythropoietin (`EPO +0.454 SD, HC3 p = 9.90e-3`), and elevated `sTfR/FTH1` (`+0.601 SD, HC3 p = 8.78e-4`).
  - **Collapses to null after biochemical menopause (`FSH`-High, `54` ME / `35` HC):** Pooled 4-cohort IPD **`HAMP = -0.112 SD (HC3 p = 0.530)`** (`FTH1 +0.102, p = 0.665`; `FTL -0.047, p = 0.846`; `EPO -0.261, p = 0.287`; `sTfR/FTH1 +0.158, p = 0.418`; IVW meta `k = 2: -0.183, p = 0.489` [with small-cell NIH `k = 3: +0.021, p = 0.934`]). Formal within-female interaction **`Case × FSH_High = +0.798 SD (p = 0.00475)`** (pooled IPD **`+0.692 SD, HC3 p = 0.0032`**).
  - **Males are opposite (`47` ME / `40` HC):** `HAMP +0.217 SD (p = 0.220)`, `FTH1 +0.422 SD (p = 0.050; meta +0.611, p = 0.0047)`, `sTfR/FTH1 -0.420 (p = 0.080)`, and NIH clinical serum ferritin is **`~3×` higher** in male ME/CFS (`196.5 vs 66.0 µg/L` SomaScan-paired; `182.0 vs 60.5 µg/L, p = 0.001` full NIH clinical cohort).
  - **Physiological response to true iron depletion (not primary hepatic `HAMP` suppression):** In NIH women, `SomaScan HAMP` tracks clinical serum ferritin tightly (`rho = +0.784, p = 7.06e-5`), `<45 y` clinical `TSAT` is markedly depressed (`16.0% vs 49.0%, MWU p = 0.0396`; full clinical `16.5% vs 49.0%, p = 0.020`) with `60%` (`6/10`; `6/9` paired) meeting `Ferritin <30 µg/L` despite normal hemoglobin (`Hb ~12.8 g/dL`), and adjusting female `HAMP` for quadratic `log2(Clinical Ferritin)` eliminates the residual completely (`-0.077 SD, p = 0.849`).
  - **NOT drug-confounded:** In paired Cornell mass-spec Metabolon (`N = 74` women), `HAMP` depletion strengthens in strictly **PPI/H2-free (`-0.584 SD, p = 0.0176`)**, **pharma-NSAID-free (`-0.734 SD, p = 0.0427`)**, **SSRI/SNRI-free (`-0.520 SD, p = 0.0375`)**, and **simultaneously 3-class drug-free women (`N = 34`, `22/12`: `-1.068 SD, p = 0.0087`; `-1.050 SD, p = 0.0101` with BMI midpoints)**.
  - **Opposite in Zurich 6M Long COVID (`Cervia-Hasler et al., Science 2024`, 5th independent SomaScan 7K cohort):** 6M Long COVID women show **elevated `HAMP` (`+0.607 SD, OLS p = 0.058, MWU p = 0.0070` [unfiltered `0.001`])**, elevated `HAMP/FTH1` (`+0.914 SD, p = 0.0073`), and an opposite `Case × SexF` interaction (`+1.372 SD, p = 0.0004`) — consistent with inflammatory iron sequestration rather than Classic ME/CFS NAID.
  - **Genetically non-causal — catches a horizontal-pleiotropy MR trap:** In hg38-matched two-sample MR (`Bell et al. 2021` -> `DecodeME Female`), naive 33-SNP `Ferritin` IVW looks significant (`-0.204, MRE p = 0.0107`), **but fails MR-Egger pleiotropy testing** (`NoMHC` 31-SNP Egger intercept **`p = 0.0097`**, Egger slope flips positive/null **`+0.199, p = 0.232`**; `DecodeME+MVP NoMHC` Egger intercept `p = 0.0040`). Restricting to the **`5` core iron-homeostasis loci (`TMPRSS6, HFE, SLC40A1, TFR2, DUOX2`; mean `F = 230.1`) is 100% null (`IVW = +0.021, MRE p = 0.9062`)**, as are non-MHC `Serum Iron` (`p = 0.656`), `TSAT` (`p = 0.893`), and `TIBC` (`p = 0.836`).
  - **Clinical/trial implication:** Do **not** treat all-comers ME/CFS or Long COVID empirically with iron (men have `3×` higher ferritin; Zurich Long COVID women have elevated `HAMP/FTH1`). Instead, screen pre-menopausal ME/CFS women with a full iron panel (`Ferritin + TSAT + CRP`, not Hb alone) and test biomarker-gated iron repletion in randomized trials (`IRON-ME`, `DRKS00039991`, is observational).

- **Choline, `PC(P-16:0/18:2)`, and resting `C6-DC/C11`:** Choline is reduced across US plasma (`k = 7, -0.186 SD, p = 0.0050`), Bergen (`FC = 0.883, q = 0.00074`), and Appelman muscle (rest `-0.693 SD, p = 0.021`; `+24h` PEM `-0.703 SD, p = 0.020`). `PC(P-16:0/18:2)` is reduced in `4/4` assayed cohorts (`N = 533, -0.393 SD, p = 4.55e-6`, `1,005`-lipid Bonferroni `0.0046`; Bergen CLP `PE(P-16:0/18:2) FC = 0.850, q = 0.031`) but attenuates with Utah `SF-36 PF` (`p = 0.087`). Resting `C6-DC/C11` is elevated across four US HD4 cohorts (`1.40–1.55×`) and Bergen (`1.71×`), inverting downward `24h` post-CPET1 in Cornell (`-0.961 SD`; `D2-POST` is `~24.5h`, `15–20 min` post-CPET2, not `48h` resting).

- **HC-trained organ aging clocks:** `0/9` organs show accelerated proteomic aging in Classic ME/CFS (`N = 272`, organismal `-0.37 y, TOST ±1.5 y p = 0.0079`) or UK Olink Pure LC (`N = 101`, Ridge `+0.19 y`, ElasticNet `-1.39 y`).

## Data Access & Usage

Controlled-access data are not redistributed. Obtain authorized files from **mapMECFS** (NIH/NINDS `U24NS105535`, RTI International), **Hoel et al. 2021/2026** (note: `PAD000026` is identical to `hoel_mmc2.xlsx` and never double-counted), **Liew et al. 2025** (`Zenodo 14772494`), **Cervia-Hasler et al. 2024** (*Science*, Zurich SomaScan 7K), **Bell et al. 2021** (*Commun Biol*), **DecodeME** (`OSF rgqs3`), **BioMapAI**, **Metabolomics Workbench** (`ST002000–ST002003`, `ST000450`), **Appelman et al. 2024**, and **GTEx v8 / HPA**. Note that Cornell SomaScan (`somalogic_fully_normalized_assay_data_export_for_rti.tsv`) is already on a `log2` scale (`median ~ 10.2`), guarded automatically against double-log2 transformation.

```bash
# Full run (or pass --section hepcidin to run the menopause/NAID/drug-free/Zurich/MR crucible):
python reproduce.py \
  --mapmecfs-dir /path/to/mapmecfs \
  --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 \
  --metabolomics-dir /path/to/biomapai_and_mw \
  --atlas-dir /path/to/gtex_and_hpa \
  --zurich-dir /path/to/zurich_cervia_hasler_2024 \
  --genetics-dir /path/to/bell2021_and_decodeme
```
