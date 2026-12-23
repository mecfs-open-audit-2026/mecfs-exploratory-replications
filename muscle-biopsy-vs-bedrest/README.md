# Skeletal Muscle Biopsy vs 60-Day Bed Rest, Post-Exertional Audits, and Living-Tissue Genetics

> **Research use only — not clinical advice:** Observational, hypothesis-generating muscle biopsy, metabolomics, transcriptomics, and genetic analyses for research, not medical advice. Biopsy cohorts are small (8–30 per group), and Long COVID is analyzed separately from ME/CFS.

**Status:** **Mixed** | **Kind of evidence:** Observational skeletal-muscle biopsy re-analyses, 60-day bed-rest benchmarks, and summary-level genetics | **Sample sizes on this page:** 23 ME/CFS patients vs matched controls in Charlton & Wüst (2026), Appelman Long COVID muscle cohort, NIH biopsies (25), and six bed-rest studies | **Seen in a second dataset in this repository:** Not examined (for ME/CFS muscle capillary density — one open ME/CFS biopsy cohort; yes for Long COVID and bed-rest comparators)  
**Verdict summary (Mixed):** Partial observational finding — capillary-per-fibre reduction reproduces from Charlton & Wüst's (2026) data (one cohort); whether it exceeds long-term inactivity is unresolved, and living-muscle RNA-seq signals are nominal.

Access: 100% Public (`Charlton & Wüst 2026` `PMC13518852`, `Appelman & Wüst 2024`, `Walitt 2024` `GSE245661`, `Aschman 2023`, six GEO bed-rest studies, `GSE351443`, `PXD083307`; links in [DETAILS.md](DETAILS.md)).

## Summary

We re-analyzed published skeletal muscle biopsies from ME/CFS and Long COVID alongside 60 days of bed rest, other muscle disorders, and genetic risk data. In Charlton & Wüst (2026), 23 ME/CFS patients had 31.3% fewer capillaries per muscle fibre than 30 matched controls, with a smaller imprecise gap at overlapping daily steps. Whether this loss exceeds years of lower activity remains unresolved: two analyses of the same bed-rest biopsies differ (about 4% vs about 19%), the healthy reference groups differed by 22% before bed rest, and 60 days cannot stand in for roughly ten years of lower activity. In separate NIH ME/CFS muscle biopsies (13 vs 12, without histology), no gene passed false-discovery-rate (FDR) control, endothelial gene-set shifts are nominal, and glutathione, `UDP-hexose`, and matriglycan genes show no loss.

## Main findings

In Charlton & Wüst (2026), ME/CFS patients have 31.3% fewer capillaries per fibre (19.7% to 41.3%) than matched controls, persisting imprecisely at overlapping steps (-21%, -38% to -0.5% sex-adjusted, 9 vs 18). Excess over inactivity remains unresolved: two analyses of the same AGBRESA thigh biopsies differ (-3.6% in 2026 vs roughly -19% in Hendrickse 2022, `PMC9745458`, Fig. 3B), bed-rest volunteers started 22% below the patient study's controls (leaving ME/CFS -12% [-25%, +4%] below pre-bed-rest volunteers), and median illness was 3,793 days (~10 years). Long COVID capillaries did not differ clearly from controls (-9.3%, -22% to +6%; bed-rest contrast -22% to +14%).

| Muscle check | Primary cohort | Result (95% CI) | Boundary / caveat |
|---|---|---|---|
| Capillary-per-fibre (`CF`) | Charlton & Wüst 2026 (23 vs 30) | -31.3% (-41.3%, -19.7%); overlap -21% (-38%, -0.5%) | Two bed-rest analyses differ (-3.6% vs ~-19%); healthy gap 22% |
| Long COVID post-PEM | Appelman & Wüst 2024 (25 vs 21) | `ETS` -31.2%, `HPLA` -1.08 log2; 24h `SDH` -23.4% (p = 0.004) | Coupled `OXPHOS` 24h change null (p = 0.69); Long COVID only |
| NIH endothelial RNA | `GSE245661` (13 vs 12; no histology) | 15-gene sprouting -0.21 (p = 0.033); minus `PanEndo` -0.02 (p = 0.68) | Walitt et al. 0 FDR genes (min q = 0.20); 5-gene set in-sample |
| Bed-rest / 24 diseases | `GSE245661` vs 6 BR + 24 muscle cohorts | Correlates +0.36 with BR; 24 cohorts match 5 selected signs at chance | `NRP1`/`ESM1`/`UGP2`/`CHAC1` overlap BR; `NQO1` averages +0.23 (pred. -0.3 to +0.8) |
| Exercise, Redox & `CSE1L` | 7 exercise cohorts + NIH RNA + 69 oxylipins | `CSE1L`/`KPNB1` 24 h recovery; selected `NQO1` -0.7 (13v12) / LC -0.9 (1 of 2 comps) | Pre-specified `NRF2` sets unshifted; `CHAC1` low-count; `GSH` & oxylipins null |
| Matriglycan / `UGP2` | 5 modalities + 31 striated-muscle arms | 0/5 matriglycan; 0/31 striated arms cleanly raise `UGP2` + glycogen | `UDP-hexose` null (p = 0.84); glucocorticoid RNA +`UGP2`/atrophy, `ERR` dKO -1.26, `AICAR` splits |

In NIH muscle RNA-seq (`GSE245661`, 13 vs 12; NCBI/STAR full-transcriptome counts, as the submitter's 11,423-gene GEO table omits `UGP2` and several transport/redox genes), ME/CFS correlates positively (+0.36) with bed rest (shuffled labels leave median 91.6% unexplained). The pre-specified 15-gene sprouting set averages -0.21 log2 (p = 0.033) and matches pan-endothelial genes (-0.02, p = 0.68); the 5-gene sprouting set was chosen in-sample (p-value invalid), and `SF-36 PF` tracking (`rho` = -0.734, `q_panel` = 0.245) is nominal without steps. Direct checks find no frank ferroptosis (muscle glutathione intact, 0 of 69 oxylipins pass FDR) and six pre-specified `NRF2` target sets show no group difference (1 of 6 nominal). Three redox-related genes selected after inspecting these biopsies (`KEAP1`, low-count `CHAC1`, `NQO1`) differ nominally (as do 10.5% of expressed genes; p-values are not valid after selection). Across all 25 biopsies, `CSE1L` (+0.160, p = 0.047) correlates with that three-gene score (`rho` = +0.69), seen among controls (~0.8) and not established among patients (0.2 to 0.4, p = 0.19). In additional muscle-exercise and genetics follow-ups (our own re-analysis, not yet externally audited; full tables in [`../ugp2-nt5c2-muscle-splicing/DETAILS.md`](../ugp2-nt5c2-muscle-splicing/DETAILS.md)), `CSE1L` (+0.195) and `KPNB1` (+0.331) are 24 h post-exercise recovery genes; the 24 other human muscle cohorts match the five selected NIH signs about as often as chance, while `NQO1` (selected for differing from bed rest; nominally lower in ME/CFS -0.7 [-1.3, -0.2] in 13 vs 12, -0.56 in 24 biopsies, and in `Aschman` 11 vs 8, -0.9 [-1.8, -0.1] against one of two comparison groups) averages slightly higher (+0.23; expected range -0.3 to +0.8; nominally lower in two). No association of `NQO1` coding variants (`NQO1*2`/`NQO1*3`) with ME/CFS appears (`NonUKB_META4` OR = 0.998, 95% CI 0.973 to 1.025); after adjustment for estimated cell composition, the `NQO1` (-0.542) and `CHAC1` (+0.802) differences are little changed (`KEAP1` attenuates 32%) and a `PRDX6` difference appears (+0.159; nominal, selected genes — p-values not valid after selection), while higher `NQO1` across 22 non-ME/CFS cohorts persists (+0.197, p = 0.0016). Meanwhile matriglycan/DGC genes rise, `UDP-hexose` is null (p = 0.84), and 0 of 31 striated-muscle perturbation arms cleanly raise `UGP2` + glycogen without trade-offs.

## What holds up and limits

In Appelman & Wüst (2024) Long COVID muscle, baseline respiration and `HPLA` are lower and histochemical `SDH` falls 24h after exertion (-23.4%, p = 0.004), while coupled `OXPHOS` drops similarly in controls (p = 0.69). Across 121 endothelial cis-genetic tests no risk signal appeared (without showing whether tissue changes are acquired), and across both 50 prior non-steroid arms and 31 striated-muscle perturbation arms, 0 tested pathways cleanly raised `UGP2` + glycogen without atrophy or stress shifts (see [ugp2-nt5c2-muscle-splicing/](../ugp2-nt5c2-muscle-splicing/)). Full 25-biopsy splicing yields 0 genome-wide hits while validating `PRDX6`/`CCDC92` sQTLs (`VGLL2`/`UGP2` isoforms nominal). A small number of libraries were flagged in quality control; results were unchanged without them. Charlton et al. noted mild symptoms, self-selection, and cross-sectional design; Walitt et al. found 0 FDR genes; and `MT-13` mRNA falls in 20-day bed rest (Z = -5.87). A second internal statistical check re-derived Charlton & Wüst (2026) capillary/bed-rest contrasts, NIH endothelial counts, and the `GSE245661` muscle-redox foundation (noting in-sample selection and unshifted pre-specified `NRF2` sets); the splicing, `PRDX6`/ferroptosis, and additional local exercise, `NQO1*2` genetics, `M4_FULL` composition-adjustment, `UGP2` perturbation, and `PRDX6`/`VGLL2` follow-up screens (several follow-up figures come from local runs, with no table or script in this repository) have not yet been audited by an independent external checker.

## Open questions and next checks

1. Why do Charlton & Wüst (2026) and Hendrickse (2022) report different day-55 capillary falls (-3.6% vs ~-19% thigh-only) for AGBRESA?
2. How much capillary loss persists when histology and RNA-seq are paired in actigraphy-matched patients and sedentary controls?
3. Does `CSE1L` `rs2252259-G` alter `CSE1L`/`KPNA3`/`XPO1` and `KEAP1`/`NQO1`/`CHAC1` responses after exertion?

## Reproduce

All data are public; runtime <1 min (`--download` fetches Charlton 2026, Appelman 2024, and `GSE351443`). `reproduce.py` computes histology/bed-rest, respirometry/metabolomics, and optional `GSR`/`NQO1`/`MT-13` checks; it omits endothelial gene-set, residual, splicing, `UGP2` screen, and `CSE1L` code (see [DETAILS.md](DETAILS.md)).

```bash
python reproduce.py --data-dir /path/to/public_muscle_files --download
python reproduce.py --data-dir /path/to/public_muscle_files \
  --rnaseq-dir /path/to/public_muscle_de_tables --adipose-dir /path/to/GSE351443
```
