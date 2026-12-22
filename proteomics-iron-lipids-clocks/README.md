# Resting Serum/Plasma Proteomics, Female Hepcidin, Endocrine Genetics, Lipids, and Clocks

> **Research use only — not clinical advice:** Observational, hypothesis-generating analyses for research and study design, not medical advice or diagnostic guidance.

**Verdict / Evidence Strength:** *Mixed — `NOTCH3` is lower in four aptamer cohorts and UK Biobank plasma (strongest in men, -0.54 SD across 5 of 5 cohorts), but also drops across 18 of 20 prevalent chronic diseases in UK Biobank, is flat or higher in chronic Long COVID, and is genetically non-causal; `MMP9` fails UK Biobank replication; lower female hepcidin (-0.52 SD) is unreplicated externally; iron/endocrine genetics and clocks show no supported signal.*

Access: Controlled-access + Public (`mapMECFS`, `BioMapAI`, `Hoel 2021/2026`, `Zenodo 14772494`, `PMC12254397`, `MSV000098368`, `DecodeME`; links in [DETAILS.md](DETAILS.md)).

## Summary

We audited resting blood proteins, iron and hormones, lipids, and aging clocks across four ME/CFS aptamer cohorts (309 participants: two serum, two plasma), one UK Biobank plasma cohort (169 vs ~13,500), three Long COVID cohorts, clinical labs, and genetic biobanks. Ten earlier scripts accidentally used the wrong platelet probes (`CCL8`/`KLKB1` instead of `PF4`/`PPBP`); replacing those estimates with true-probe values (from our `NOTCH3` re-run and an independent reviewer's four-cohort re-derivation; secondary `HAMP` strata, sex-interaction, step-severity, and 2-day CPET scans still need re-running) narrows the findings sharply. `MMP9` and nine granule proteins average lower in the aptamer cohorts (mainly Bergen serum), yet `MMP9` is not lower in UK Biobank plasma. `NOTCH3` is lower across all five ME/CFS cohorts (especially men) and survives true-platelet, step, fasting, and SSRI checks, yet a UK Biobank multi-disease specificity check (`Sun 2023`) shows `NOTCH3` drops across 18 of 20 prevalent chronic conditions (GERD, dyslipidemia, smoking, BMI, medication count), is flat or higher in four chronic Long COVID cohorts, and is null in causal genetics and living muscle — ruling it out as an ME/CFS-specific biomarker. Lower female hepcidin (about half a standard deviation) is the clearest signal inside the four cohorts, remains unreplicated outside them, and lacks genetic support for a large causal effect, while thyroid, sex-hormone, cortisol, and aging-clock tests show no supported signal.

## Main findings

Across four zero-overlap ME/CFS SomaScan cohorts (`Bergen`/`NIH` serum; `Cornell`/`Columbia` plasma) with true `PF4`/`PPBP` probes (`2697-7`/`4544-4`), `NOTCH3` (-0.39 SD in the independent reviewer's check, RE p = 0.005, I² = 33%, proteome q = 0.054; -0.42 SD in our own true-probe re-run), `HSPG2` (-0.41, RE p = 0.10; 63% attenuated adjusting for `LAMA2` and vascular markers), `CDH5` (-0.35), and `NRP1` (-0.24) are lower, while `VWF` (+0.40/+0.41 in Zurich Long COVID) and `ANGPT2` are not established. In one UK Biobank plasma cohort (`PMC12254397`, out-of-sample test pre-specified by an independent reviewer from Beentjes 2025), `NOTCH3` is lower (-0.27, one-sided p = 0.0002; men -0.42 vs women -0.16, one-sided p = 0.039; our 5-cohort male meta -0.54 SD, I² = 0%, p = 7.7e-6; sex diff p = 0.0095). Follow-up specificity checks show `NOTCH3` is lower in 18 of 20 prevalent chronic diseases in `UKB-PPP` (`Sun 2023`, explaining 34%–42% of the UKB ME/CFS gap via BMI/smoking/medications/comorbidities, though it rises with age and mortality), is flat or higher across four chronic Long COVID cohorts (`UK Olink -0.03`, `Zurich -0.23`, `PXD054533 -0.14`, `Beimers +0.27 q = 0.020`), has null common `cis-pQTL` MR (`rs4808238` OR = 1.03–1.08), and is non-significant in NIH skeletal muscle (-0.19, p = 0.24). Conversely, `MMP9` (-0.46 across the four aptamer cohorts, mostly Bergen serum, which first reported neutrophil-protein drops; moving with 10 granule proteins, mean -0.42) is not lower in UK Biobank plasma (+0.085, one-sided p = 0.865) and was higher in a small ELISA study (`PMC13278969`, 18 vs 18, purchased controls). In chronic PASC DIA proteomics (`MSV000098368`, two waves vs the same 44 controls), `FCN3`, `C4B`, `NOTCH3`, `NRP1`, and `HSPG2` move upward and 0 of 1,729 lipids pass 5% within-assay FDR.

| Domain | Primary comparison | Headline result (95% CI) | Replication / boundary |
|---|---|---|---|
| `NOTCH3` & vascular | 4 ME/CFS (true `PF4`/`PPBP`) + UKB | 5-coh -0.32 (-0.45, -0.20); Men -0.54 (I² 0%) | Not ME-specific (18/20 UKB diseases), flat/up in LC, MR null |
| `MMP9` & 10 granules | 4 ME/CFS (2 serum, 2 plasma) + UKB | ME4 -0.46 (-0.68, -0.24), I² 66%; UKB +0.085 (-0.07, +0.24) | Mostly Bergen serum (-0.93); moves with 10 granules; not UKB |
| Female hepcidin (`HAMP`) | 4 ME/CFS cohorts + MR + `LDSC rg` | All women -0.52 (-0.79, -0.26), I² 0%, q = 0.02 | Unreplicated outside 4 cohorts (absent UKB); menopause suggestive |
| Iron/thyroid/sex/HPA MR | 30 GWAS + NIH/Utah clinical labs | 0/390 main MR FDR hits; NIH total `T3` excludes >0.24 drop | Moderate iron/cortisol ORs (~0.75–1.5) open; units in details |
| Lipids & aging clocks | Choline/`PC(P-16:0/18:2)`; 9 organ + 5 DNAm | Choline & `PC(P-16:0/18:2)` lower; 0/9 organ & 0/5 DNAm fast | `DunedinPACE` p = 0.84 unvalidated tissues; saliva >=5.2–7.9 yr |

Across all women in the four cohorts, hepcidin (`HAMP`) is -0.52 SD (I² = 0%, q = 0.02) and survives drug, fasting, IBS, and estrogen-proxy exclusions; female ferritin is weaker (RE -0.35; NIH female lab ferritin +0.02, 9 vs 10; men are higher on lab ferritin and `FTH1|FTL`). A menopause split is suggestive (`Dx × FSH_High` p = 0.0089, q = 0.10) but relies on Cornell, age `>=55 vs <45` interactions are null (p = 0.16–0.55), Columbia and Cornell disagree post-menopause (I² = 70%–91%), and the `FSH` probe is excluded on the probe quality list, so measured menopausal status is needed. Hepcidin is absent from UKB and unreplicated outside these cohorts. Genetic tests yield 0 of 390 main MR hits (27 non-core ferritin variants fail outside the UK, p = 0.29–0.35; heavy-bleeding `rg` matches in both sexes), while moderate iron/cortisol effects remain open.

## What holds up and limits

In the 1,359-protein sex scan (0 FDR hits), the four iron markers re-describe these cohorts; choline, `PC(P-16:0/18:2)`, and `C6-DC/C11` replicate across US and Norwegian plasma; and 0 of 9 organ and 0 of 5 DNAm clocks run fast. Exploratory `HAMP` strata, the 1,359-protein sex scan, step-severity (`ANTXR2` +0.472; `GSTM1` q = 0.016; vascular markers flat), and 2-day CPET scans used the wrong platelet probes and need re-running. Independent review re-derived the four resting ME/CFS proteomics cohorts (`NOTCH3`, `MMP9`, female hepcidin) and pre-specified and ran the UK Biobank `NOTCH3`/`MMP9` test; our own true-probe `NOTCH3` re-run and UKB multi-disease specificity screen (`Sun 2023`), lipids, organ/DNAm clocks, and spinal-fluid checks were not externally re-run. `reproduce.py` uses true `PF4`/`PPBP` (`MMP9` -0.54) but omits vascular markers, UKB, `MSV000098368`, step-severity, and DNAm clocks.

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
