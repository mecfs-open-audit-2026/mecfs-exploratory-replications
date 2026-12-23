# Resting-Plasma Null Checks, Confound Audits, and Replicated Blood Signals

> **Research use only — not clinical advice:** Observational, hypothesis-generating blood biomarker audits for research, not medical advice or diagnostic guidance.

**Status:** **Null check** | **Kind of evidence:** Observational resting blood proteomics, metabolomics, serotonin, endocrine, clotting, and mold-panel checks | **Sample sizes on this page:** Four ME/CFS plasma/serum cohorts (Utah, Cornell, Germain 2020/2018, Bergen) and public post-COVID cohorts | **Seen in a second dataset in this repository:** Yes (across four discovery cohorts for serotonin, endocrine, and clotting equivalence checks)  
**Verdict summary (Null check):** Mixed resting baseline — uncorrected ±0.25 SD equivalence holds for cortisol, `DHEA-S`, pregnenolone sulfate, tryptase, and 29 of 69 clotting proteins; most markers remain undecided, `PRCP` and `IL13` are nominally higher, and `methionine sulfoxide` and lower PUFA-acylcarnitines replicate across four US cohorts.

Access: Controlled-access + Public (`mapMECFS`, `BioMapAI`, `ST002000–ST002003`, `ST004940`/`ST004941`, `Hoel 2021/2026`, `Zenodo 14772494`, `MSV000098368`; [DETAILS.md](DETAILS.md)).

## Summary

We tested eight blood panels plus redox, lipid, and hormone assays on resting blood across four ME/CFS cohorts (two serum, two plasma) and two Long COVID cohorts. Average resting levels show equivalence within a quarter of a standard deviation (uncorrected) for cortisol, `DHEA-S`, pregnenolone sulfate, tryptase, and 29 of 69 clotting proteins, while most markers are undecided and `PRCP` and `IL13` are nominally higher. Across four US cohorts, higher oxidized methionine (`methionine sulfoxide`) and lower polyunsaturated acylcarnitines replicate without lipid peroxidation, while chronic Long COVID lipids yield 0 of 1,729 hits at 5% within-assay false-discovery-rate (FDR) control. Bulk resting averages do not test microclots, acute flares, or post-exertional tissue shifts.

## Main findings

At an exploratory ±0.25 SD margin (a small difference) across four ME/CFS aptamer cohorts (`Bergen`/`NIH` serum; `Cornell`/`Columbia` plasma), UK Olink Long COVID, and US/Norwegian metabolomics, uncorrected equivalence holds for `DHEA-S` (90% CI -0.16 to +0.16), pregnenolone sulfate (-0.14 to +0.17), US cortisol (-0.21 to +0.15; Hoel 2021 also reported null Bergen morning cortisol despite supplement FC = 1.70), and `TPSAB1` (-0.23 to +0.16). Equivalence holds for 29 of 69 clotting proteins uncorrected (1 corrected; 7 nominal, 33 undecided; `FGA`, `FGG`, `VWF`, `SERPINE1` fail). `PRCP` (+0.34, p = 0.004) and `IL13` (+0.31, p = 0.007) are nominally higher.

| Panel / assay | Cohorts | Primary result (90% or 95% CI) | Boundary / caveat |
|---|---|---|---|
| Clotting & complement (69) | 4 ME + Olink | 0/69 FDR; 29/69 TOST ±0.25 (1 corr) | 7 nominal, 33 undecided (`FGA`/`FGG`/`VWF`/`SERPINE1` fail) |
| CIRS, gut, kinin, MCAS | 4 ME + Olink + 6 US | `TPSAB1`/`KIT`/`KNG1` pass; `PRCP` +0.34, `IL13` +0.31 | `MMP9` -0.54 aptamer (not UKB +0.085); citrulline p = 0.056 |
| Thyroid & steroidome | NIH/Utah + US/Bergen | US cortisol & `DHEA-S` pass; NIH `T3` > -0.24 | Bergen morning cortisol null (supp FC 1.70); `T4` varies |
| Serotonin & Cat I–III AAs | 4–6 US + Bergen | No 5-HT gap; 3 screened -0.02 (-0.29, +0.25) | Equivalence not shown in 3 screened (p = 0.08); assay SSRIs |
| Redox (`MetSO`, PUFA-AC) | 4 US (N = 422) + 69 oxylipins | `MetSO` +0.310 (BH 0.029, I² = 0%); PUFA-AC down | 0/69 oxylipins FDR; no frank ferroptosis |
| PASC lipids (`MSV000098368`) | 1,729 `LipiDex2` lipids | 0/1,729 at 5% within-ome FDR (q = 0.072–0.191) | 696/1,729 Acute COVID; PUFA ratio null (p = 0.46) |

Serotonin shows no average gap across four cohorts with or without assay-detected `SSRI`/`SNRI` users (68%–91% lower). SSRI use was read from the assay, not records (Utah covers only a venlafaxine metabolite); in the three screened cohorts (n = 190), equivalence is not shown (-0.02, 90% CI -0.29 to +0.25, p = 0.08). Citrulline is slightly lower (-0.14 [-0.29, +0.004], p = 0.056). Conversely, `methionine sulfoxide` rises (+0.310, BH = 0.029, I² = 0%) and PUFA-acylcarnitines fall across 4 of 4 US cohorts while 0 of 69 oxylipins pass. Companion metabolomics checks — covering independently calibrated plasma `Free Glucuronate` (+0.35 SD, 95% interval +0.04 to +0.66, six cohorts; prediction interval −0.33 to +1.03; not exceptional among 524 metabolites, flat in one cohort, uncertain above other sugar acids, medicines unsettled) alongside additional local follow-up checks *(not yet externally audited; no raw tables in this repository)* for the disuse-linked collagen marker `5-Gal-OH-Lys` vs. purged pure `LacCer` (`DrugFree` p = 0.854) and Beentjes et al. 2025 UKB bilirubin and liver-enzyme attribution — are documented in [`../proteomics-iron-lipids-clocks/`](../proteomics-iron-lipids-clocks/).

## What holds up and limits

Resting proteomics fails continental transfer (`Bergen ↔ Cornell` area under the receiver-operating-characteristic curve [AUC] 0.48–0.55) and 0 of 13 Utah outcomes beat baselines; drug-free metabolomics transfers modestly (`Utah → Cornell` AUC = 0.734, p = 0.0001). US amino-acid checks (`6-AA` +0.054, TOST p = 0.018) use fasting/mixed plasma, not Fluge & Mella's (2016) non-fasting serum. At ±0.20 SD, `DHEA-S` and pregnenolone sulfate pass; cortisol and `TPSAB1` fail. For Japanese serum (`ST004940`, 28 vs 10), storage time differs by three years (2020 vs 2023), separate analytical runs are not stated, and medication covariates are absent; ask depositors before publishing (`ST004941` feces, 15 vs 15: 0/28 FDR). A second internal statistical check re-derived group-level equivalence, serotonin, cortisol, and clotting panels; `MSV000098368` lipids, oxylipins, and Japanese serum/feces cohorts were not externally re-run.

## Open questions and next checks

1. Does resting `methionine sulfoxide` replicate on quantitative LC-MS with antioxidants?
2. Would non-fasting serum reconcile US amino-acid nulls with Fluge & Mella (2016)?
3. Do `PRCP` (+0.34) and `IL13` (+0.31) replicate, and can `ST004940` depositors clarify batching and drugs?

## Reproduce

Obtain files listed in [DETAILS.md](DETAILS.md) (1–3 min), which holds full 90% CIs, TOST lists, labs, oxylipins, lipids, and transfer checks.

```bash
python reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```
