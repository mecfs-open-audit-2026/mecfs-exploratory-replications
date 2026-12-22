# Resting Serum/Plasma Proteomics, Female Hepcidin, Endocrine Genetics, Lipids, and Clocks

> **Research use only — not clinical advice:** Observational, hypothesis-generating analyses for research and study design, not medical advice or diagnostic guidance.

**Verdict / Evidence Strength:** *Mixed / exploratory — `NOTCH3` is lower in four aptamer cohorts and UK Biobank plasma (health-selection caveat); `MMP9` is lower in aptamer cohorts (mostly Bergen serum) but not UK Biobank; lower female hepcidin (-0.52 SD) is unreplicated outside these cohorts; iron/endocrine genetics and clocks show no supported signal.*

Access: Controlled-access + Public (`mapMECFS`, `BioMapAI`, `Hoel 2021/2026`, `Zenodo 14772494`, `PMC12254397`, `MSV000098368`, `DecodeME`; links in [DETAILS.md](DETAILS.md)).

## Summary

We audited resting blood proteins, iron and hormones, lipids, and aging clocks across four ME/CFS aptamer cohorts (309 participants: two serum, two plasma), UK Biobank plasma (169 vs ~13,500), three Long COVID cohorts, clinical labs, and genetic biobanks. Earlier scripts accidentally used the wrong platelet probes (`CCL8`/`KLKB1` instead of `PF4`/`PPBP`); re-running with true platelet probes and checking UK Biobank narrows the findings sharply. `MMP9` and nine granule proteins average lower in the aptamer cohorts (mainly Bergen serum), yet `MMP9` is not lower in UK Biobank plasma. `NOTCH3` is lower in both, though UK Biobank's general-health filter leaves ME/CFS specificity open. Lower female hepcidin (about half a standard deviation) is the clearest signal inside the four cohorts, remains unreplicated outside them, and lacks genetic support for a large causal effect, while thyroid, sex-hormone, cortisol, and aging-clock tests show no supported signal.

## Main findings

Across four zero-overlap ME/CFS SomaScan cohorts (`Bergen`/`NIH` serum; `Cornell`/`Columbia` plasma) with true `PF4`/`PPBP` probes (`2697-7`/`4544-4`), `NOTCH3` (-0.39 SD, RE p = 0.005, I² = 33%, proteome q = 0.054), `HSPG2` (-0.41, RE p = 0.10; 63% attenuated adjusting for `LAMA2` and vascular markers), `CDH5` (-0.35), and `NRP1` (-0.24) are lower, while `VWF` (+0.40/+0.41 in Zurich Long COVID) and `ANGPT2` are not established. In UK Biobank plasma (`PMC12254397`), `NOTCH3` replicates lower (-0.27, p = 0.0002; women -0.16), though cases required poor/fair health and controls good/excellent health. Conversely, `MMP9` (-0.46 across the four aptamer cohorts, mostly Bergen serum, which first reported neutrophil-protein drops; moving with 10 granule proteins, mean -0.42) is not lower in UK Biobank plasma (+0.085, p = 0.865) and was higher in a small ELISA study (`PMC13278969`, 18 vs 18, purchased controls). In chronic PASC DIA proteomics (`MSV000098368`, two waves vs the same 44 controls), `FCN3`, `C4B`, `NOTCH3`, `NRP1`, and `HSPG2` move upward and 0 of 1,729 lipids pass 5% within-assay FDR.

| Domain | Primary comparison | Headline result (95% CI) | Replication / boundary |
|---|---|---|---|
| `NOTCH3` & vascular | 4 ME/CFS (true `PF4`/`PPBP`) + UKB | ME4 -0.39 (-0.60, -0.17); UKB -0.27 (-0.43, -0.12) | Stable in RE (I² 33%) & UKB; health-selection caveat |
| `MMP9` & 10 granules | 4 ME/CFS (2 serum, 2 plasma) + UKB | ME4 -0.46 (-0.68, -0.24), I² 66%; UKB +0.085 (-0.07, +0.24) | Mostly Bergen serum (-0.93); moves with 10 granules; not UKB |
| Female hepcidin (`HAMP`) | 4 ME/CFS cohorts + MR + `LDSC rg` | All women -0.52 (-0.79, -0.26), I² 0%, q = 0.02 | Unreplicated outside 4 cohorts (absent UKB); menopause suggestive |
| Iron/thyroid/sex/HPA MR | 30 GWAS + NIH/Utah clinical labs | 0/390 main MR FDR hits; NIH total `T3` excludes >0.24 drop | Moderate iron/cortisol ORs (~0.75–1.5) open; units in details |
| Lipids & aging clocks | Choline/`PC(P-16:0/18:2)`; 9 organ + 5 DNAm | Choline & `PC(P-16:0/18:2)` lower; 0/9 organ & 0/5 DNAm fast | `DunedinPACE` p = 0.84 unvalidated tissues; saliva >=5.2–7.9 yr |

Across all women in the four cohorts, hepcidin (`HAMP`) is -0.52 SD (I² = 0%, q = 0.02) and survives drug, fasting, IBS, and estrogen-proxy exclusions; female ferritin is weaker (RE -0.35; NIH female lab ferritin +0.02, 9 vs 10; men are higher on lab ferritin and `FTH1|FTL`). A menopause split is suggestive (`Dx × FSH_High` p = 0.0089, q = 0.10) but relies on Cornell, age `>=55 vs <45` interactions are null (p = 0.16–0.55), Columbia and Cornell disagree post-menopause (I² = 70%–91%), and the `FSH` probe is excluded on the probe quality list, so measured menopausal status is needed. Hepcidin is absent from UKB and unreplicated outside these cohorts. Genetic tests yield 0 of 390 main MR hits (27 non-core ferritin variants fail outside the UK, p = 0.29–0.35; heavy-bleeding `rg` matches in both sexes), while moderate iron/cortisol effects remain open.

## What holds up and limits

In the 1,359-protein sex scan (0 FDR hits), the four iron markers re-describe these cohorts; choline, `PC(P-16:0/18:2)`, and `C6-DC/C11` replicate across US and Norwegian plasma; and 0 of 9 organ and 0 of 5 DNAm clocks run fast. Step-severity (`ANTXR2` +0.472; `GSTM1` q = 0.016; vascular markers flat) and 2-day CPET scans used wrong platelet probes and need re-running. `reproduce.py` uses true `PF4`/`PPBP` (`MMP9` -0.54) but omits vascular markers, UKB, `MSV000098368`, step-severity, and DNAm clocks.

## Open questions and next checks

1. Does lower `NOTCH3` persist without UK Biobank's poor-vs-good health filter?
2. Does lower female hepcidin (-0.52 SD) replicate with measured menopausal status, lab ferritin, and iron/contraceptive logs?
3. Do step-severity (`ANTXR2`, `GSTM1`, `PROS1`) and 2-day CPET scans hold with true `PF4`/`PPBP` probes?

## Reproduce

Obtain controlled-access files listed in [DETAILS.md](DETAILS.md) (2–5 min), where full vascular, Zurich, UKB, MR, lab, lipid, and clock tables live.

```bash
python reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw \
  --atlas-dir /path/to/gtex_and_hpa --zurich-dir /path/to/zurich_cervia_hasler_2024 \
  --genetics-dir /path/to/bell2021_and_decodeme
```
