# Trial-Design and Wearable-Engineering Audits (Tier A — Public / Simulation)

Standalone Python checks testing wearable normalization leakage, observational equivalence of movement-to-pulse lags, heart-rate pacing formula geometry, actigraphy trial power under FDA jump-to-reference (J2R) missingness, cross-tissue LINCS L1000 reversal antagonism, two-arm Difference-in-Differences (DiD) biomarker-gate identifiability, and live OpenFDA FAERS disproportionality safety signals.

**Scope:** Every sub-check runs strictly on **100% public data**, the **live public OpenFDA API**, or **self-contained statistical simulations**. No controlled-access data, participant identifiers, or hardcoded result tables are included. Methodological research only — not clinical or medical advice.

---

## Usage

```bash
# Self-contained simulations only (zero external files or network required):
python reproduce.py --check all
python reproduce.py --check did-gate

# With public PLoS ONE 2022 supplements (DOI 10.1371/journal.pone.0274472; auto-download optional):
python reproduce.py --check power-sim --download --bergen-dir ./data

# With a cached public SigCom LINCS l1000_mean_cp matrix (TSV or TSV.gz):
python reproduce.py --check lincs-antagonism --lincs-file /path/to/l1000_matrix.tsv.gz

# Live public OpenFDA FAERS query (no API key required):
python reproduce.py --check faers

# Full live run across all checks:
python reproduce.py --check all --bergen-dir ./data --lincs-file /path/to/l1000_matrix.tsv.gz --live-faers
```

---

## Summary of Live-Verified Sub-Checks

| `--check` | Data Source | Key Reproduced Output |
|---|---|---|
| `ranking-leakage` | Self-contained simulation (`N = 450`, 3 days × 900 min) | Demonstrates backward leakage from per-day rank normalization: inside an identical-distribution 6h shared window (true AR1 roughness higher on short days, frozen baseline scale `+0.09985 [+0.09577, +0.10393]`), per-day ranking flips sign to `-0.10733 [-0.11117, -0.10350]`. Replacing only future PM hours shifts the score by `-0.16078`, and Shapley decomposition attributes `+171.3%` of the net reversal to later PM records (`-71.5%` shared, `+0.2%` AM). |
| `pulse-twins` | Exact mathematical rotation + optional public PLoS ONE 2022 (`s005.xlsx`, `N = 27`) | Constructs two observationally identical models (`max |Cov_A - Cov_B| = 6.939e-18` across lags `-18..18`, spectral density lower bound `0.4724`): a prior latent-state model vs a direct delayed-reversal model producing identical `D1 = +0.0680`, `D2 = -0.0310`, `D3 = -0.0420`. Shows lag-heavy watch daily-RHR smoothing flips `D2` from `-0.0310` to `+0.0223` without changing physiology. In public Bergen daily resting pulse (`s005.xlsx`), `D1 = +0.0570 [+0.0332, +0.0808]`, `D2 = +0.0474 [+0.0045, +0.0902]`, `D3 = +0.0231 [-0.0270, +0.0732]`. |
| `pacing-math` | Self-contained synthetic cohort (`N = 1,000`/phenotype) | Compares `Karvonen 50% HRR`, `55%/60% APMHR`, `Workwell RHR+15`, and `min(RHR+20, 0.55×APMHR)` across synthetic chronotropic-incompetence (`CI=0.62`: `Karvonen` `+39.3 bpm` bias, `100.0%` `>+10 bpm` over simulated ATHR vs `RHR+15` `+1.2 bpm`, `0.0%` `>+10 bpm`), normal-CI (`CI=0.85`), and high-RHR POTS-like (`CI=0.92`) profiles. |
| `power-sim` | Public PLoS ONE 2022 (`s003`, `s005`, `s006`) + 5,000-trial MC J2R (`N = 120`, `α = 0.025`) | `28d log(Steps)` achieves `r(0,24w) = 0.8990` (`1 - r² = 0.1919`) vs `7d Raw Steps` `0.7002` (`0.5097`, `-62.4%` variance / `2.66×` efficiency) and `SF-36 PF` `0.7376` (`0.4560`, `N = 26`). Empirical missingness across `162` 28-day blocks (`4,536` days) is `0.99%` (`≥24/28d = 98.1%`). Paired Fitbit vs SenseWear (`s006.xlsx`, `N = 26`, `421` days) shows `+982 steps/d` mean overcount (mean `+36.7%`, median `+30.0%`, `r = 0.947`, severity `ρ = -0.288, p = 1.69e-09`). Under 20% J2R dropout (`d = 0.50`), `28d log(Steps)` retains `99.2%` digital-only / `99.6%` dual-primary power (vs `76.4%` / `93.6%` for `7d Raw Steps`); at `47%` dropout, `76.4%` / `91.5%` (vs `36.6%` / `83.2%`). |
| `lincs-antagonism` | Public SigCom LINCS `l1000_mean_cp` (`33,608` compounds × 6 tracks) | Captures Pole-1 vs Pole-2 cross-tissue antagonism: `CD14_Mono ↔ Vascular ρ = +0.5898` and `CD8 ↔ Muscle ρ = +0.4797`, while `CD14_Mono ↔ Muscle ρ = -0.4136`, `Vascular ↔ CD8 ρ = -0.3583`, and `Vascular ↔ Muscle ρ = -0.4288`. Multiplicity yields **`0 / 33,608`** passing `BH-FDR < 0.05` (3-axis perm `min q = 0.6721`; 4-axis perm `min q = 0.9781`; 4-axis Gaussian `min q = 0.0520`). |
| `did-gate` | Self-contained 30,000-rep simulation + exact noncentral-`t` power (`n = 20/arm`) | Audits one-arm IgG-depletion/reconstitution pass criteria (`patient 1.38 → 1.06 → 1.34`, `baseline control 1.00`): a one-arm rule passes identically (`99.68%` in standalone 30k replicates; `99.75%` in full-grid lock) whether **`84.2%`**, **`50.0%`**, **`23.2%`** (proportional loss), or **`0.0%`** (equal absolute loss, `control 1.00 → 0.68`) of the `0.38` patient–control excess disappears. Replacing it with the required two-arm paired **Difference-in-Differences (`Δ[Patient − Control]`) + ratio gate** eliminates false passes (`0.0%` at `0%` / `23%` excess loss) while showing `n = 20/arm` delivers only **`35.3%` power** (`α = 0.01` one-sided, optimistic `SD = 0.0783`; `9.5%` at `SD = 0.15`) to confirm `> 50%` excess removal under a plausible `h = 0.08` control drop (`63.2%` excess erased). |
| `faers` | Live OpenFDA FAERS API (`All = 21,054,159`; `HCP = 10,076,796`; `≥65y HCP = 2,358,051`) | All-salt RORs [95% CI]: `Midodrine` supine HTN (`≥65y HCP 489.41 [304.53, 786.55]`; `HCP 476.44 [320.52, 708.19]`), `Fludrocortisone` supine HTN (`HCP 359.41 [224.46, 575.50]`) & hypokalaemia (`HCP 4.60 [3.77, 5.61]`), `Pyridostigmine` supine HTN (`HCP 4/5,122, 66.71 [24.62, 180.76]` — co-prescription confounding noted below), `IV FCM` vs `IV FDI` hypophosphataemia (`All 447.23 [418.89, 477.49]` vs `59.64 [42.84, 83.03]`), `Metoclopramide` TD (`HCP 3.13 [2.53, 3.88]`), `Haloperidol` EPS (`HCP 39.93 [38.02, 41.93]`), `S. boulardii` fungaemia/sepsis (`All 4.28 [2.98, 6.15]`). |

### Companion Trial-Design Safeguards (Methodological Context)
- **Dual-baseline safeguard (`home + rested pretest`):** In Cornell 2-day CPET symptom diaries (`n = 72`), Day-8 PEM worsening (`≥ 2` points) classified `33 / 72` (`45.8%`) patients as worse relative to a rested pre-test baseline versus only `2 / 72` (`2.8%`) relative to an earlier ordinary home questionnaire — requiring **both** an ordinary multi-day home baseline and a rested pre-challenge baseline in PEM challenges and clinical trials.
- **Sex-stratified randomization & baseline objective-function ANCOVA:** Small-`N` ME/CFS trials should enforce sex-stratified block randomization with pre-registered ITT (avoiding imbalances such as `6/6` men assigned to placebo in `NCT03674541`, where primary `ΔVO2peak` shifted from `+53.6 mL/min, p = 0.043` in women only to `+12.1 mL/min, p = 0.690` ITT), and adjust follow-up objective function for baseline objective walking/activity (cutting 52-week 6-minute walk MSE by `-35.0%` in PACE `N = 458`, complementary to the `2.66×` efficiency gain from `28-day log(Steps)` above).

---

## Omissions and Honest Caveats

- **Empirical patient-level analyses omitted from Tier A:** Individual CPET + tilt-table evaluation of HR pacing formulas (which uses controlled-access NIH intramural and Cornell `mapMECFS` cohorts), full NHANES PhysioNet minute-level clinic-visit regressions, and randomized Chennai workday trial replays are **not** bundled here. This module deliberately restricts itself to 100%-public inputs and self-contained statistical simulations.
- **OpenFDA FAERS disproportionality caveats:** Spontaneous reports cannot establish incidence rates or causality. The `4 / 5,122` `Pyridostigmine` supine-HTN HCP reports reflect neurogenic orthostatic-hypotension co-prescribing (e.g. concurrent pressors) rather than isolated cholinesterase-inhibitor hypertension.
- **LINCS L1000 caveat:** Perturbation scores derive from transformed cell lines exposed at supraphysiological concentrations (typically ~10 µM) and are hypothesis-generating only. `0 / 33,608` passing FDR supports skepticism of single-compound transcriptomic reversal claims.
- **Power-simulation caveat:** J2R attenuation assumes missing active-arm endpoints revert to the placebo trajectory; real trial missingness depends on illness-related dropout patterns and site protocols. The public Bergen dataset (`N = 27`) is small and yields wide uncertainty on clinical-PRO correlations.
- **Dependencies:** Standard `numpy`, `scipy`, `pandas`, and `openpyxl` (no extra packages required).

## Upstream Public References

- **PLoS ONE 2022 Bergen Wearable Study:** DOI `10.1371/journal.pone.0274472` (`s003`, `s005`, `s006`).
- **SigCom LINCS Metadata & Data API:** Ma'ayan Lab (`https://maayanlab.cloud/sigcom-lincs`, `l1000_mean_cp`).
- **OpenFDA FAERS API:** `https://api.fda.gov/drug/event.json`.
- **Related public methodological context:** Stanford wearable reference dataset (`PMC8799466`); Chennai workday randomization (`doi:10.1093/qje/qjab013`); NHANES PhysioNet minute-level step counts (`v1.0.3`).
