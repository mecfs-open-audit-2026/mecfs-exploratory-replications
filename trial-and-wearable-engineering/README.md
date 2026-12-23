# Clinical Trial Design and Wearable Engineering Audits

> **Research use only — not clinical advice:** Methodological trial-engineering benchmarks and spontaneous-report queries only; not medical or prescribing advice. No small counts or range ends are printed.

**Status:** **Methods tool** | **Kind of evidence:** Actigraphy variance benchmarks, cross-cohort activity-proteomics checks, simulations, and spontaneous-report queries | **Sample sizes on this page:** 27 Bergen wearable participants, 104 patients across two activity-proteomics cohorts (Bergen and Cornell), and 72 Cornell CPET patients | **Seen in a second dataset in this repository:** Yes (for ANTXR2 activity association across Bergen and Cornell; not examined outside the two-cohort scan)  
**Verdict summary (Methods tool):** Methodological benchmarks — confirms backward normalization leakage, pulse-lag ambiguity, one-arm assay pass inflation, and higher 28-day `log(Steps)` precision (ratio 2.66, CI 1.1–6.0 in n = 27); in our own true-`PF4`/`PPBP` proteomics re-run (not yet externally audited), `ANTXR2` remains the top activity-associated protein (104 patients, two cohorts — step count in Bergen, active minutes in Cornell; not tested outside the scan), while `ALDOA`'s pooled estimate falls in Cornell plasma (serum unchanged) and within-patient `LEP` is null (case-control unchanged).
**Access:** 100% Public (public supplements, live OpenFDA API, simulations)  
**Sources:** [Bergen wearables](https://doi.org/10.1371/journal.pone.0274472) (`s003`, `s005`, `s006`), [SigCom LINCS](https://maayanlab.cloud/sigcom-lincs), [OpenFDA FAERS](https://api.fda.gov/drug/event.json), `NCT03674541`.

## Summary

ME/CFS and Long COVID trials can generate false positives or miss real effects due to avoidable measurement traps. This module runs seven public checks covering normalization leakage, resting-pulse ambiguity, pacing geometry, multi-week step-count power, two-arm laboratory pass rules, compound-screen multiplicity, and drug-safety reports. In public Bergen actigraphy, 28-day log steps leave less unexplained variance than 7-day raw steps. In our own cross-cohort proteomics re-run using true platelet probes (`PF4` `2697-7` and `PPBP` `4544-4`, not yet audited by an outside checker), `ANTXR2` remains the top activity-associated protein after the probe correction (104 patients across two cohorts — step count in Bergen, active minutes in Cornell; not tested outside the scan) and drops 58%–67% after activity adjustment, whereas `ALDOA`'s pooled fixed-effect estimate falls 60%–67% driven by Cornell plasma while the two serum cohorts are unchanged, and within-patient `LEP` (never significant after correction) is clearly null with its case-control difference unchanged.

## Main findings

Preprocessing and smoothing can produce apparent physiological shifts: per-day rank normalization leaks afternoon activity into an identical morning window (+171.3% of the roughness reversal), two pulse models match across 37 lags while watch resting-heart-rate smoothing flips Day 2 (-0.031 to +0.022), and synthetic pacing comparisons assuming a low-CI threshold ~14 bpm above rest show `Karvonen 50% HRR` overshooting while `Workwell RHR + 15` sits 18 to 22 bpm below threshold in normal-CI and POTS-like groups.

Multi-week objective activity strengthens endpoints and biomarker adjustment. Across 27 Bergen participants (0.99% missing days), 28-day `log(Steps)` outperforms 7-day raw steps over 24 weeks (r = 0.899 vs 0.700; ratio 2.66 [1.1, 6.0], or 1.7 [0.7, 4.0] for a 15% rise; 99.2% vs 76.4% power under an analytic J2R approximation at 20% dropout). In our own true-`PF4`/`PPBP` (`2697-7`/`4544-4`) 1,359-protein re-run across Bergen and Cornell (not yet externally audited), `ANTXR2` (+0.513 SD/SD, Benjamini–Hochberg false-discovery rate [BH-FDR] = 5.12e-7; Bergen step count +0.612, p = 7.8e-7; Cornell active minutes +0.360, p = 0.0083) remains the top activity-associated protein after the probe correction (104 patients, two cohorts; not tested outside the scan; direct-activity FDR hits expand from 5 to 11), with activity adjustment attenuating `ANTXR2` by 66.5% in pooled ME severity (55.6% [16.8%–104.9%] in Bergen; S1 I² = 89%, RE p = 0.16) and 57.8% [18.7%–161.0%] in Cornell case-control (N = 92). In an additional local proteomics follow-up *(own local analysis, not yet externally audited; no raw table in this repository)*, `ANTXR2` also ranks #4 UP proteome-wide in the HERITAGE 20-week endurance-training study (`Robbins/Mi 2023`, N = 654, p = 7.1e-27), and 5 of 8 top ME/CFS-depleted divergent proteins sit in the top 306 training-UP proteins (OR = 24.50, p = 5.21e-5; 0 of 8 causal genetically; [`../proteomics-iron-lipids-clocks/`](../proteomics-iron-lipids-clocks/)). Meanwhile, `ALDOA`'s pooled fixed-effect estimate falls 60%–67% driven by Cornell plasma (-0.03; pooled SE shrinks 0.073 to 0.042; serum cohorts unchanged: Bergen -0.40, NIH -0.29, I² 0% to 84%, RE p = 0.12, Bergen activity +0.46, p = 6e-6), within-patient `LEP` (never significant after correction) is clearly null (p = 0.265/0.334; case-control +0.22, p = 0.001 unchanged), and `GSTM1` moves to borderline (S2 q = 0.0529). A one-arm IgG-depletion rule passes 99.7% at 0% removal (assumed means/SDs) vs 0% under a two-arm DiD gate (35.3% power, n = 20/arm), LINCS immune/muscle tracks oppose each other (50k perms cannot detect one compound), and OpenFDA reports pressors together with supine HTN and `FCM` more often with hypophosphataemia than `FDI`.

| `--check` | Input | Headline Result | Key Limit |
|---|---|---|---|
| `ranking-leakage` | Sim (450) | Per-day ranking flips window (+0.100 to -0.107) | Use frozen baseline scale |
| `pulse-twins` | Math + Bergen (27) | Two models match (6.9e-18); watch flips Day 2 | Lags cannot identify state |
| `pacing-math` | Synthetic (1,000/grp) | `Karvonen` +39.3 low-CI; `RHR+15` -18 to -22 others | Assumes low-CI ~14 bpm |
| `power-sim` | Bergen (27) + J2R | 28d `log(Steps)` ratio 2.66 (1.1–6.0); Fitbit +982 | Single-center N = 27 |
| `lincs-antagonism` | LINCS (33,608) | Opposite poles (-0.41 to -0.43); 0/33,608 FDR | 50k perms floor q = 0.67 |
| `did-gate` | 30k sim + power | One-arm 99.7% false pass; DiD 0% (35.3% power) | Assumed means/SD (n = 20) |
| `faers` | OpenFDA (21.1M) | Supine HTN (pressors), hypophosphataemia (`FCM`) | No rates; co-prescribing |

## What holds up and limits

Companion safeguards: dual baselines (`home` + `rested pre-test`: Day-8 worsening >= 2 occurs in 33 of 72 Cornell patients relative to a rested baseline versus a much lower rate relative to an ordinary home baseline) and sex-stratified randomization (`NCT03674541` documents a "randomization error" leaving severe sex imbalance across arms — 6 male participants allocated exclusively to placebo — shifting `ΔVO2peak` from +53.6 in 39 women to +12.1, p = 0.69 across all 45 randomized participants). Limits: Bergen N = 27 gives wide CIs (per-person Fitbit error vs steps rho = -0.27, p = 0.18), our true-`PF4`/`PPBP` `ANTXR2`/`LAMA2` activity-covariate proteomics re-run has wide bootstrap intervals (`LAMA2` case-control attenuation 9.2% [-70%, +171%]) and has not been audited by an outside checker, and OpenFDA reflects co-prescribing (excluding midodrine/droxidopa drops fludrocortisone supine-HTN ROR from 359 to 20 [2.8, 141]). A second internal statistical check re-derived the wearable precision, leakage, pacing, and DiD assay benchmarks; the true-`PF4`/`PPBP` proteomics re-run, LINCS antagonism, and OpenFDA FAERS queries were not externally re-run.

## Open questions / next checks

1. Does 28-day `log(Steps)` keep its precision gain over 7-day raw steps in multicenter trials?
2. In independent cohorts with uniform wrist actigraphy in both patients and controls, how closely does `ANTXR2` case-control attenuation match Cornell's 58% estimate?
3. Do primary-cell screens show the same cross-tissue antagonism as LINCS cancer lines?

## Reproduce

```bash
python reproduce.py --check all                      # self-contained (~5 s)
python reproduce.py --check power-sim --download --bergen-dir ./data
python reproduce.py --check faers                    # live OpenFDA (~15 s)
```

Full tables, Fitbit benchmarks, `ANTXR2`/`LAMA2` proteomics, and FAERS details: [DETAILS.md](DETAILS.md).
