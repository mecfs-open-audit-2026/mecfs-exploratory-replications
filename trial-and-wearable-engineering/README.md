# Clinical Trial Design and Wearable Engineering Audits

> **Research use only — not clinical advice:** Methodological trial-engineering benchmarks and spontaneous-report queries only; not medical or prescribing advice.

**Verdict / Evidence Strength:** *Methodological benchmarks — confirms backward normalization leakage, pulse-lag ambiguity, one-arm assay pass inflation, and higher 28-day `log(Steps)` precision (ratio 2.66, CI 1.1–6.0 in `n = 27`); exploratory `ANTXR2`/`LAMA2` step-covariate proteomics requires re-running with true platelet probes.*  
**Access:** 100% Public (public supplements, live OpenFDA API, simulations)  
**Sources:** [Bergen wearables](https://doi.org/10.1371/journal.pone.0274472) (`s003`, `s005`, `s006`), [SigCom LINCS](https://maayanlab.cloud/sigcom-lincs), [OpenFDA FAERS](https://api.fda.gov/drug/event.json), `NCT03674541`.

## Summary

ME/CFS and Long COVID trials can generate false positives or miss real effects due to avoidable measurement traps. This module runs seven public checks covering normalization leakage, resting-pulse ambiguity, pacing geometry, multi-week step-count power, two-arm laboratory pass rules, compound-screen multiplicity, and drug-safety reports. In public Bergen actigraphy, 28-day log steps leave less unexplained variance than 7-day raw steps. An exploratory cross-cohort proteomics check also linked `ANTXR2` and `LAMA2` to measured daily steps, though that script used mislabelled platelet probes (`CCL8`/`KLKB1` instead of `PF4`/`PPBP`) and requires re-running before those estimates are treated as verified.

## Main findings

Preprocessing and smoothing can fabricate physiological shifts: per-day rank normalization leaks afternoon activity into an identical morning window (+171.3% of the roughness reversal), two pulse models match across 37 lags while watch resting-heart-rate smoothing flips Day 2 (-0.031 to +0.022), and synthetic pacing comparisons assuming a low-CI threshold ~14 bpm above rest show `Karvonen 50% HRR` overshooting while `Workwell RHR + 15` sits 18 to 22 bpm below threshold in normal-CI and POTS-like groups.

Multi-week objective steps strengthen endpoints and biomarker adjustment. Across 27 Bergen participants (0.99% missing days), 28-day `log(Steps)` outperforms 7-day raw steps over 24 weeks (r = 0.899 vs 0.700; ratio 2.66 [1.1, 6.0], or 1.7 [0.7, 4.0] for a 15% rise; 99.2% vs 76.4% power under an analytic J2R approximation at 20% dropout). In a preliminary 1,359-protein run across Bergen and Cornell (*caveat: used mislabelled platelet probes `CCL8`/`KLKB1` instead of `PF4`/`PPBP`, pending re-run*), `ANTXR2` (`BH-FDR = 7.64e-7`) tracked measured daily steps more closely than self-report (steps correlate r = 0.69 with `SF-36 PF`), and step-adjusting within-patient `SF-36 PF` slopes attenuated `ANTXR2` by 66.4% and `LAMA2` by 69.2%. A one-arm IgG-depletion rule passes 99.7% at 0% removal (assumed means/SDs) vs 0% under a two-arm DiD gate (35.3% power, `n = 20/arm`), LINCS immune/muscle tracks oppose each other (50k perms cannot detect one compound), and OpenFDA reports pressors together with supine HTN and `FCM` more often with hypophosphataemia than `FDI`.

| `--check` | Input | Headline Result | Key Limit |
|---|---|---|---|
| `ranking-leakage` | Sim (450) | Per-day ranking flips window (+0.100 to -0.107) | Use frozen baseline scale |
| `pulse-twins` | Math + Bergen (27) | Two models match (6.9e-18); watch flips Day 2 | Lags cannot identify state |
| `pacing-math` | Synthetic (1,000/grp) | `Karvonen` +39.3 low-CI; `RHR+15` -18 to -22 others | Assumes low-CI ~14 bpm |
| `power-sim` | Bergen (27) + J2R | 28d `log(Steps)` ratio 2.66 (1.1–6.0); Fitbit +982 | Single-center N = 27 |
| `lincs-antagonism` | LINCS (33,608) | Opposite poles (-0.41 to -0.43); 0/33,608 FDR | 50k perms floor q = 0.67 |
| `did-gate` | 30k sim + power | One-arm 99.7% false pass; DiD 0% (35.3% power) | Assumed means/SD (`n = 20`) |
| `faers` | OpenFDA (21.1M) | Supine HTN (pressors), hypophosphataemia (`FCM`) | No rates; co-prescribing |

## What holds up and limits

Companion safeguards: dual baselines (`home` + `rested pre-test`: Day-8 worsening `>= 2` occurs in 33 of 72 Cornell patients vs rested versus fewer than five of 72 vs home) and sex-stratified randomization (`NCT03674541` cites a "randomization error" placing all 6 men in placebo, shifting `ΔVO2peak` from +53.6 in 39 women to +12.1, p = 0.69 in 45). Limits: Bergen `N = 27` gives wide CIs (per-person Fitbit error vs steps rho = -0.27, p = 0.18), the `ANTXR2`/`LAMA2` step-covariate proteomics used mislabelled platelet probes and needs re-running (and applies only to within-patient `SF-36 PF` slopes), and OpenFDA reflects co-prescribing (excluding midodrine/droxidopa drops fludrocortisone supine-HTN ROR from 359 to 20 [2.8, 141]). Independent review re-derived the wearable precision, leakage, pacing, and DiD assay benchmarks; the preliminary `ANTXR2`/`LAMA2` proteomics, LINCS antagonism, and OpenFDA FAERS queries were not externally re-run.

## Open questions / next checks

1. Does 28-day `log(Steps)` keep its precision gain over 7-day raw steps in multicenter trials?
2. At matched steps, how much of the case-control `ANTXR2`/`LAMA2` shift persists?
3. Do primary-cell screens show the same cross-tissue antagonism as LINCS cancer lines?

## Reproduce

```bash
python reproduce.py --check all                      # self-contained (~5 s)
python reproduce.py --check power-sim --download --bergen-dir ./data
python reproduce.py --check faers                    # live OpenFDA (~15 s)
```

Full tables, Fitbit benchmarks, `ANTXR2`/`LAMA2` proteomics, and FAERS details: [DETAILS.md](DETAILS.md).
