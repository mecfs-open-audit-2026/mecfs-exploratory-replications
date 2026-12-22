# Resting Serum/Plasma Proteomics, Female Hepcidin, Endocrine Genetics, Lipids, and Clocks

> **Research use only — not clinical advice:** Observational, hypothesis-generating analyses for research and study design, not medical advice or diagnostic guidance.

**Verdict / Evidence Strength:** *Mixed — `NOTCH3` is lower on average in four discovery cohorts and passed one pre-set UK Biobank test (with poor health built into the comparison), yet specificity to ME/CFS is not established; `MMP9` fails UK Biobank; lower female hepcidin (-0.525 SD) is unreplicated externally; iron/endocrine genetics and clocks show no supported signal.*

Access: Controlled-access + Public (`mapMECFS`, `BioMapAI`, `Hoel 2021/2026`, `Zenodo 14772494`, `PMC12254397`, `MSV000098368`, `DecodeME`; links in [DETAILS.md](DETAILS.md)).

## Summary

We audited resting blood proteins, iron and hormones, lipids, and aging clocks across four ME/CFS discovery aptamer cohorts (309 participants: two serum, two plasma), one UK Biobank plasma cohort (169 vs ~13,500), four chronic Long COVID cohorts, clinical labs, and genetic biobanks. Ten earlier scripts mislabelled platelet probes (`CCL8`/`KLKB1` instead of `PF4`/`PPBP`); we replaced those estimates with our own true-probe (`2697-7`/`4544-4`) re-run across all four cohorts (step-severity, pooled female iron strata, and 2-day CPET; not yet audited by an outside checker). `MMP9` and nine granule proteins average lower in the discovery cohorts (mainly Bergen serum) but not in UK Biobank plasma. `NOTCH3` is lower on average in the four discovery cohorts and passed one pre-set UK Biobank test (poor health built into the comparison), yet it is also lower in common diagnoses, mixed in Long COVID, and null in causal genetics and muscle, so ME/CFS specificity is not established. Under true platelet probes, `ANTXR2` holds as the #1 daily-step protein while `ALDOA` collapses 60%–67% and within-ME `LEP` drops to null; pooled female hepcidin (-0.525 SD) remains unreplicated externally, and endocrine genetics and aging clocks show no supported signal.

## Main findings

Across the four discovery SomaScan cohorts (`Bergen`/`NIH` serum; `Cornell`/`Columbia` plasma) with true `PF4`/`PPBP` probes, `NOTCH3` averages -0.39 SD in the independent reviewer's check (RE p = 0.005, I² = 33%, proteome q = 0.054; -0.42 SD in our re-run, with NIH +0.05 [-0.65, +0.76] fully adjusted), alongside lower `HSPG2` (-0.41, 63% attenuated on `LAMA2`/vascular markers), `CDH5` (-0.35), and `NRP1` (-0.24), while `VWF` and `ANGPT2` are not established. Reported separately in UK Biobank plasma (`PMC12254397`, pre-specified by an independent reviewer with poor-vs-good health built into the comparison), `NOTCH3` is -0.273 SD (-0.425 to -0.122; two-sided p = 0.0004, one-sided p = 0.0002). A larger male drop (47 male patients across the four discovery cohorts) was noticed afterwards and is not confirmed in UK Biobank (men -0.42 vs women -0.16; difference -0.26 [-0.60, +0.09], p = 0.14; 2nd of 1,359 in our earlier sex scan, FDR 0.43). The UK Biobank ME/CFS protein profile closely resembles general ill health: `NOTCH3` is lower in 18 of 20 common recorded diagnoses (`Sun 2023`, mean -0.05 SD, as are 91 of 2,940 proteins; includes acute infections and no smoking adjustment), lower in 44 (asthma, reflux, lipid disorders) and higher in 67 of 253 pre-draw conditions (`Deng 2025`), and separately lower with higher BMI (~-0.02 SD direct), smoking, and medication count. It persists after fasting in one cohort (Bergen), was little changed by activity in one cohort (Cornell, imprecise: attenuation CI -30% to +146%), and antidepressant adjustment could not be tested. Across four chronic Long COVID cohorts, `NOTCH3` is mixed (no clear difference in three: full pool -0.12 [-0.33, +0.10], age/sex -0.25 [-0.48, -0.03]; higher in `Beimers` DIA +0.268 log2, ~+0.40 SD, mixed controls); common `cis-pQTL` MR (`rs4808238`) and NIH muscle (-0.19, p = 0.24) are null. `MMP9` (-0.46 across the four aptamer cohorts, moving with 10 granule proteins, mean -0.42) is not lower in UK Biobank plasma (+0.085, one-sided p = 0.865).

| Domain | Primary comparison | Headline result (95% CI) | Replication / boundary |
|---|---|---|---|
| `NOTCH3` & vascular | 4 discovery cohorts + UKB (reported separately) | 4-coh -0.42 (-0.39 rev.); UKB -0.27 (2-sided p = 0.0004) | Poor-health filter in UKB; lower in 18/20 diagnoses (91/2,940 proteins) & mixed in LC; specificity not established |
| `MMP9` & 10 granules | 4 ME/CFS (2 serum, 2 plasma) + UKB | ME4 -0.46 (-0.68, -0.24), I² 66%; UKB +0.085 (-0.07, +0.24) | Mostly Bergen serum (-0.93); moves with 10 granules; not UKB |
| Female hepcidin (`HAMP`) | 4 ME/CFS (true `PF4`/`PPBP`) + MR + `LDSC` | All women -0.525 (-0.80, -0.25), I² 0%, p = 0.0002 | Unreplicated outside 4 cohorts (absent UKB); menopause suggestive |
| Step-severity & CPET | 1,359 proteins (true `PF4`/`PPBP`, own re-run) | `ANTXR2` #1 steps (+0.513, q = 5.1e-7); 0/1,359 CPET | `ALDOA` collapses 60%–67%; `LEP` null; `GSTM1` S2 q = 0.053 |
| Iron/thyroid/sex/HPA MR | 30 GWAS + NIH/Utah clinical labs | 0/390 main MR FDR hits; NIH total `T3` excludes >0.24 drop | Moderate iron/cortisol ORs (~0.75–1.5) open; units in details |
| Lipids & aging clocks | Choline/`PC(P-16:0/18:2)`; 9 organ + 5 DNAm | Choline & `PC(P-16:0/18:2)` lower; 0/9 organ & 0/5 DNAm fast | `DunedinPACE` p = 0.84 unvalidated tissues; saliva >=5.2–7.9 yr |

Across all women in the four cohorts under true `PF4`/`PPBP` probes, pooled hepcidin (`HAMP`) is -0.525 SD ([-0.801, -0.248], p = 0.0002, I² = 0%, all 4 cohorts negative; independent reviewer's check -0.52, q = 0.02) and pooled `FTL` is -0.438 SD (p = 0.0036; NIH female lab ferritin +0.02, 9 vs 10; men are higher on lab ferritin and `FTH1|FTL`, `HAMP Dx × SexFemale = -0.729, p = 0.0023`). A menopause split remains suggestive (`Dx × FSH_High = +0.730, p = 0.0084`) but depends on Cornell, age `>=55 vs <45` interaction stays null (`p = 0.127`), high-`FSH` cohorts disagree (`I² = 86%`), and the `FSH` probe is on the probe-quality exclusion list, so measured menopausal status is needed. Hepcidin is absent from UKB and unreplicated outside these cohorts. Genetic tests yield 0 of 390 main MR hits (27 non-core ferritin variants fail outside the UK, p = 0.29–0.35; heavy-bleeding `rg` matches in both sexes), while moderate iron/cortisol effects remain open.

## What holds up and limits

In our own true-`PF4`/`PPBP` re-run (`r = 0.434–0.968` between true probes vs `|r| <= 0.147` for the old mislabelled probes), `ANTXR2` (`15559-5`) holds as #1 for objective daily steps (`+0.513 SD/SD, BH-FDR = 5.12e-7`, attenuating 66.5% in pooled ME severity and 57.8% in Cornell case-control; direct-step FDR hits rise from 5 to 11) and Cornell 2-day CPET stays null (`0/1,359` `Dx × Time` and `Sex × Dx × Time` hits under `PC1/PC2 + TruePlt`, with `PC2` tracking true platelet activation at `r = +0.912`). Conversely, true platelet control reveals honest downgrades: `ALDOA` collapses 60%–67% (`S1 q = 0.025 -> 0.466`, `S2 p = 0.615`, consistent with ex vivo platelet release), `LEP` within-ME severity drops to null (`p = 0.265/0.334`), `GSTM1` moves to borderline (`S2 q = 0.0529`, 0 S2 FDR hits), and `PROS1` stays nominal (`S2 p = 0.039`). Choline, `PC(P-16:0/18:2)`, and `C6-DC/C11` replicate across US and Norwegian plasma, and 0 of 9 organ and 0 of 5 DNAm clocks run fast. Independent review re-derived the four resting ME/CFS proteomics cohorts (`NOTCH3`, `MMP9`, female hepcidin), pre-specified and ran the UK Biobank `NOTCH3`/`MMP9` test, and audited the UK Biobank `NOTCH3` specificity and Long COVID summary checks; our own Stage 22 true-probe re-runs (step-severity, pooled female iron strata, and 2-day CPET), `NOTCH3` genetics/muscle checks, secondary drug/fasting iron exclusions, lipids, organ/DNAm clocks, and spinal-fluid checks have not been audited by an outside checker. `reproduce.py` uses true `PF4`/`PPBP` (`MMP9` -0.54) but omits vascular markers, UKB, `MSV000098368`, step-severity, 2-day CPET, and DNAm clocks.

## Open questions and next checks

1. Does lower `NOTCH3` persist without UK Biobank's poor-vs-good health filter?
2. Does lower female hepcidin (-0.525 SD) replicate with measured menopausal status, lab ferritin, and iron/contraceptive logs?
3. Do independent cohorts replicate the step-coupled `ANTXR2` drop and verify borderline `GSTM1` (`S2 q = 0.053`) and nominal `PROS1` by mass spectrometry and deletion genotyping?

## Reproduce

Obtain controlled-access files listed in [DETAILS.md](DETAILS.md) (2–5 min), where full vascular, Zurich, UKB, MR, lab, lipid, and clock tables live.

```bash
python reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw \
  --atlas-dir /path/to/gtex_and_hpa --zurich-dir /path/to/zurich_cervia_hasler_2024 \
  --genetics-dir /path/to/bell2021_and_decodeme
```
