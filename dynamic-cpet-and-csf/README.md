# Dynamic Post-CPET and CSF Replications (Tier B — Controlled-Access Required)

Standalone Python reproduction script testing five dynamic exertion-response and central catecholamine hypotheses across controlled-access US ME/CFS cohorts.

**Data access & privacy notice:** **No controlled-access data, participant identifiers, or hardcoded fallback results are included in this folder.** Running `reproduce.py` without authorized local files exits cleanly with status `2` and prints upstream access instructions. All outputs are strictly aggregate statistics. These exploratory analyses are **hypothesis-generating**, not clinical advice or diagnostic/treatment recommendations.

---

## Required Controlled-Access Datasets

Pass one or more local directories via `--data-dir` (searched recursively by exact filename):

| Upstream Portal / Study | Required Files | Checks Using Them |
|---|---|---|
| **Cornell 2-day CPET (via `mapMECFS`, NIH/NINDS `U24NS105535`)** | `somalogic_fully_normalized_assay_data_export_for_rti.tsv`, `somalogic_fully_normalized_phenotype_export_for_rti.tsv`, `somalogic_fullynormalized_codebook.tsv`, `metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv`, `metabolon_plasma_origscale_phenotype_export_for_rti.tsv`, `demographic_detail_export_for_rti_2024_04_12.tsv.txt` | `mybpc1`, `fumarate`, `dual-dilution` |
| **NIH Intramural PI-ME/CFS (`16-N-0058`, via `mapMECFS`)** | `datafile-seahorse-mitochondrial-function_cpet.csv`, `datafile-demographics-dataset.csv` | `seahorse` |
| **Targeted HPLC CSF Catecholamines (NIH `16-N-0058` / Aregawi et al.)** | `Supplementary File 1 Indiv. Data.xlsx` (sheet `Data`) | `csf-catecholamines` |

Apply for controlled access directly via **`mapMECFS`** (`https://www.mapmecfs.org`). An optional repeatable `--exclude-id <id>` flag allows reproducing sensitivity runs that omit a documented shipping/pre-analytical outlier (zero raw participant IDs are stored in code or documentation).

---

## Usage

```bash
python reproduce.py --check all \
  --data-dir /path/to/mapmecfs_cornell \
  --data-dir /path/to/mapmecfs_nih \
  --data-dir /path/to/nih_csf_catecholamines

# Individual sub-checks:
python reproduce.py --check mybpc1|fumarate|seahorse|csf-catecholamines|dual-dilution \
  --data-dir /path/to/authorized_dir [--exclude-id <outlier_id>]
```

---

## Summary of Live-Verified Aggregate Results

| `--check` | Cohort & Sample Size (Aggregate) | Key Reproduced Statistics |
|---|---|---|
| `mybpc1` | Cornell paired `D1-PRE → D2-PRE` (`N = 124`: `75 ME / 49 HC` excluding 1 flagged shipping outlier; `N = 125` unexcluded) | SomaScan `7648-9` (`MYBPC1`, Dilution `20.0`, `ColCheck=PASS`): raw 24h mean delta `HC +0.1234` vs `ME -0.0471`. ANCOVA `M1 Base` `β = -0.2091, t = -4.04, p = 9.516e-05, WC3_p = 0.00220`; `M2 +TubeQC` `β = -0.2169, p = 6.353e-05, WC3_p = 0.00201`; `M3 +TubeQC+GlobalMed` `β = -0.2255, t = -4.31, p = 3.670e-05, perm10k = 0.0002, WC3_p = 0.00058`; `M4 +TubeQC+Δ15m Lac+Suc` (`N = 93`) `β = -0.2181, t = -3.04, p = 3.261e-03, WC3_p = 0.03498`. Negative in **5/5** sex & site strata (`F p=0.0087`, `M p=0.0202`, `Site 1 p=0.0029`, `Site 2 p=0.0411`, `Site 3 p=0.0413`). |
| `fumarate` | Cornell Metabolon HD4 (`N = 93`: `53 ME / 40 HC` excluding 1 flagged outlier; `N = 94` unexcluded) | **Repeat `D2-POST \| D1-POST` (`~24.5h`, 15–20 min post-CPET2):** raw delta `HC +0.0045` vs `ME -0.1590`; base ANCOVA `β = -0.2826, t = -3.62, p = 5.064e-04, WC3_p = 0.19846`; `+Δ15m Lac+Suc` (`N = 92`) `β = -0.3095, t = -3.74, p = 3.393e-04, perm10k = 0.0001, WC3_p = 0.06480`; `1:1 Δ15m_Lactate`-matched (`30` pairs, `n = 60`, `ME +1.344` vs `HC +1.272`) `β = -0.3382, t = -3.34, p = 1.5378e-03`. By contrast, cumulative `D2-POST \| D1-PRE` attenuates under `+Lac+Suc` (`p = 8.075e-03`) and `1:1` matching (`p = 5.8984e-02`). |
| `seahorse` | NIH Intramural paired PBMC OCR (`N = 17`: `8 ME / 9 HV`) | `24h` and `48h` metrics are all null (`p ≥ 0.25`). At **`72h vs Baseline`**: `Basal` `β_z = -0.970, p = 0.0452 (perm10k = 0.0214, WC3_p = 0.2939)`, `Maximal Respiration` `β_z = -1.119, p = 0.0580 (perm10k = 0.0496, WC3_p = 0.2447)`, `ATP Production` `β_z = -0.812, p = 0.0567 (perm10k = 0.0285, WC3_p = 0.3398)`, `Spare Resp Capacity` `β_z = -1.133, p = 0.0738`. Small-N exploratory — fails `WC-Drop-3`. |
| `csf-catecholamines` | NIH `16-N-0058` HPLC (`N = 122`: `16 PI-ME/CFS [12 drug-free]`, `34 PASC [28 drug-free]`, `32 PD`, `40 HV`) | **Drug-free `PI-ME/CFS vs HV` (OLS `Age+Sex`, `log2`):** `CSF_MHPG` `11/36, -11.9%, d = -1.20, p = 1.544e-02, FDR = 0.0404`; `CSF_DHPG` `12/40, -23.2%, d = -0.94, p = 1.286e-02, FDR = 0.0404`; `CSF_NE` `12/40, -37.0%, d = -0.76, p = 6.164e-02, FDR = 0.0986`; `CSF_DOPA` `p = 2.021e-02, FDR = 0.0404`; `CSF_DOPAC` `p = 1.107e-02, FDR = 0.0404`; `CSF_HVA` null (`p = 0.359`). Catechol-active drugs within post-viral patients (`10 vs 35–40`) strongly lower `CSF_MHPG` (`p = 7.42e-03`), `CSF_DHPG` (`p = 1.95e-02`), and `DHPG/NE` (`p = 4.06e-03`). |
| `dual-dilution` | Cornell 4-timepoint SomaScan (`N = 109`: `66 ME / 43 HC`; `6,811 PASS`, `149` dual-dilution pairs, `6,406` strict single-probe assays) | Slopes fit **only** on HC Day-1 predict out-of-sample ME patient variance: **Renin (`3396-54`)** `R² = 95.75%` (`D1`), `96.52%` (`D2`), `93.70%` (`Morning`); **EPO (`5813-58`)** `R² = 73.61%` (`D1`), `77.47%` (`D2`), `67.12%` (`Morning`); **all 6,406 strict single-probe assays** `60.59% [50.5%, 67.7%]` (`D1`), `49.18% [34.2%, 61.1%]` (`D2`), `51.75% [36.3%, 63.7%]` (`Morning`). **`2,403 / 6,406`** probes exceed `R² > 50%` on both days (`209 > 90%`). Raw `ρ(REN, EPO)` collapses from `+0.852 → -0.134` (`D1`) and `+0.865 → +0.000` (`D2`) after adjustment. Within-site `D1` `ρ(D, REN) = 0.959 / 0.988 / 0.980`. Bin-centered sensitivity retains `95.07% / 96.95%` for Renin and `49.73% / 43.09%` combined. |

---

## Honest Caveats and Limitations

- **Timing correction (`fumarate`):** Cornell `D2-POST` plasma was drawn **`~24.5h` after Day 1** (`15–20 min` immediately post-CPET2), **not** at `48h` resting recovery. Repeat `D2-POST | D1-POST` fumarate fails strict `WC-Drop-3` (`p = 0.0648` with `+Lac+Suc`; `p = 0.1985` unadjusted) and awaits external repeat-CPET replication.
- **Unlinked CPET keys:** Cornell molecular records and clinical CPET Watts/VO2 tables use separate unlinked keys; exertion adjustment relies on biochemical Day-1 `15m` `Δlactate` and `Δsuccinate` proxies rather than direct individual mechanical work.
- **Single-outlier sensitivity:** Excluding the single documented pre-analytical/shipping outlier sharpens `fumarate` (`p = 0.0305 → 5.064e-04`, `N = 94 → 93`); `mybpc1` is already strong with (`p = 3.435e-05, N = 125`) or without (`p = 3.670e-05, N = 124`) exclusion.
- **Small-sample limits:** NIH PBMC Seahorse (`N = 17`: `8 ME / 9 HV`) and drug-free `PI-ME/CFS` CSF catecholamines (`n = 11–12` cases) have limited power and require independent replication.
- **Dual-dilution ambiguity:** High `R²` against the 149-pair median disagreement proves strong shared variation across dilutions in Cornell plasma, but does **not** uniquely separate assay/handling effects from a shared biological matrix shift. Subtracting control-slope predictions is a sensitivity check, not a replacement for orthogonal validation (e.g., ELISA / targeted MS).
- **Dependencies:** Standard `numpy`, `scipy`, `pandas`, and `openpyxl` (no extra packages required).
