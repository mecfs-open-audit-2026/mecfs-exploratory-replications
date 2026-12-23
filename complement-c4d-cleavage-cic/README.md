# Sub-Gene Complement `C4d / C4_gamma` Ratios in ME/CFS and Long COVID Proteomics

> **Research use only — not clinical advice:** Exploratory proteomic re-analyses only; not clinical or medical advice.

**Status:** **Null check** | **Kind of evidence:** Public mass-spectrometry proteomics re-analyses of IgG pull-downs, neat plasma, and extracellular vesicles | **Sample sizes on this page:** 106 IgG pull-down runs (PXD065439), four neat post-COVID plasma cohorts (383 participants), and external EV/proteomics deposits | **Seen in a second dataset in this repository:** No (the PXD065439 domain shift does not replicate across four neat post-COVID plasma cohorts or external EV deposits)  
**Verdict summary (Null check):** Single-cohort exploratory observation — altered `C4` domain ratio (cause unknown) in Protein G-captured IgG eluates (`PXD065439`) and `ALEILQ` shift in `PXD036969`; post-COVID ME/CFS in `PXD065439` cannot be separated from run order, four post-COVID neat-plasma cohorts (383 participants) are null, and Oslo ME/CFS vesicles (99 participants) neither confirm nor exclude it.
**Access:** 100% Public (EBI PRIDE, iProX, UniProt)  
**Primary sources:** [Liu 2026](https://doi.org/10.1016/j.bbih.2026.101187) (`PXD065439`), `PXD036969`, `PXD050202`, `PXD067474`, `PXD072203` (`PMC13312568`), `PXD066724`, `PXD061113`, `PXD051939`, `PXD076216`, UniProt (`P0C0L4`, `P0C0L5`, `P01024`).

## Summary

Standard proteomics averages all peptides of complement `C4` into one abundance score, hiding relative domain shifts. Re-analyzing public mass-spectrometry tables strictly with identical `C4A = C4B` peptides finds a lower `C4d`-to-gamma ratio in one Charité study of Protein G-captured IgG and co-purified proteins (`PXD065439`) and a lower cleavage-junction peptide (`ALEILQ`) in one Austrian Long COVID plasma cohort (`PXD036969`). Neither pattern generalizes to four post-COVID neat-plasma cohorts (383 participants) or Oslo ME/CFS vesicles (99 participants). Because `C4d` per IgG is not lower in `PXD065439`—higher gamma and beta signals move the ratio—this altered `C4` domain ratio has an unknown cause and requires independent Protein G eluate replication.

## Main findings

In `PXD065439` (Liu et al. 2026, Charité, 106 runs; serum IgG affinity-captured on Protein G beads), gene-level `C4` (p = 0.109) and `C4A`/`C4B` inside `C4d` (p = 0.468) are flat. Across the three interleaved batches (`1336`, `1367`, `1480`; n = 35), `SharedOnly_C4d_vs_gamma` is -0.43 log2 (95% CI -0.76 to -0.11, p = 0.011; without batch `1367`: -0.24, p = 0.12), keeping the same sign in batch `1481` after date and order adjustment (two-period meta -0.362, p = 0.0007; zero missed-cleavage `MC == 0`: -0.404, p = 2.76e-4). However, `C4d` per IgG is not lower (+0.12 [-0.09, +0.33]); higher `C4_gamma` (+0.40, p = 0.003) and `C4_beta` (+0.29, p = 0.013) drive the shift, so an affinity eluate cannot separate proteolysis from co-capture. It led 20 tested ratios (unadjusted false-discovery rate [FDR] 0.15; perm p = 0.037 across 16 C3/C4 ratios), post-COVID ME/CFS in batch `1481` cannot be separated from run order (r = 0.88; estimate moves only from -0.40 unadjusted to -0.35, 95% CI -0.84 to +0.13, p = 0.15 with order), and MS/MS-only yields -0.287 (p = 0.012) over two periods vs -0.15 (p = 0.14) over four batches.

Externally, `PXD036969` anchors lower `ALEILQ` (q = 0.0078) and `C3a`-to-beta (-0.418, p = 0.0499), yet neither shift generalizes. Four post-COVID neat-plasma cohorts (N = 383) are null (+0.0187, p = 0.512). In `PXD072203` (Oslo ME/CFS SEC-EVs, N = 99, reconstructed from MaxQuant binaries consistent with the paper's Perseus pipeline), 93.2% of MS1 signal is plasma corona, `SharedOnly_C4d_vs_gamma` shifts from -0.39 (p = 0.054) to -0.27 (p = 0.21) after red-cell adjustment (-0.23 [-0.67, +0.20] full QC, neither confirming nor excluding the eluate estimate), and `ALEILQ` is flat (+0.011; 3 external cohorts N = 259: +0.0188, p = 0.843).

| Cohort & Fraction | N | `SharedOnly_C4d_vs_gamma` | `ALEILQ_vs_SharedBeta` | Verdict |
|---|---:|---:|---:|---|
| `PXD065439` Protein G eluate | 35 + 41 | Early-3 -0.43; `MC == 0` -0.404 | Early-3 -0.004; B1481 -0.640* | Altered C4 ratio, cause unknown |
| `PXD036969` Long COVID plasma | 39 | Null (in 4-cohort neat pool) | -0.333 (p = 0.0013); `MC == 0` -0.341 | Anchor for `ALEILQ` / `C3a` |
| 4 Post-COVID neat plasmas | 383 | +0.0187 (p = 0.512, I² = 0%) | Non-anchor (170): +0.0236 (p = 0.84) | Null in post-COVID neat plasma |
| `PXD072203` Oslo SEC-EVs | 99 | -0.39 raw; -0.27 RBC-adj (p = 0.21) | +0.011 (p = 0.95); 3-ext +0.0188 | Neither confirms nor excludes (93.2% corona) |
| Specificity & artifact checks | 355+ | Lyme/viral CSF & `MC == 0` MIS-C null | Met-ox & histone CIC null | 6 candidate artifacts ruled out |

*\*`PXD065439` `ALEILQ` vs gamma is batch-`1481` driven; Early-3 `ALEILQ` vs beta is flat.*

## What holds up and limits

Strict `MC == 0` filtering eliminates acute-phase trypsin artifacts (`PXD051939`), and re-analysis rules out six artifacts or nulls (biobank Met-oxidation in `PXD050202`, histone sequestration and `iC3b des-Arg1303` in `PXD065439`, a batch `1481` chymotryptic shift, and `Q_Alb`-confounded CSF deamidation in `PXD076216`). Limits: both `PXD065439` periods share one lab (batch `1481` gives 25% p < 0.05 on 44 control ratios), `PXD072203`'s CI (-0.67 to +0.20) neither confirms nor excludes the eluate estimate, all four neat plasmas are post-COVID studies, and 52 complement MR tests find no genetic support. A second internal statistical check re-derived the `PXD065439` and `PXD072203` peptide ratios from public tables; raw `.raw` XIC scans, `PXD036969`/`PXD050202`/`PXD067474`, and complement MR were not externally re-run.

## Open questions / next checks

1. Does `SharedOnly_C4d_vs_gamma` replicate in an independent, injection-interleaved Protein G cohort using heavy-isotope peptides?
2. Do paired `CR1` and `C4BP`/`CFI` assays separate proteolysis from intact-`C4` co-capture?
3. Can an independent haemolysis index in `PXD072203` test red-cell carry-over?

## Reproduce

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python3 reproduce.py --cache-dir ./cache --out-dir ./results
```

Downloads ~95 MB (~1–3 min; add `--skip-csf` to omit `PXD067474`). Full tables, Oslo Perseus/haemoglobin audit, and artifact checks are in [DETAILS.md](DETAILS.md).
