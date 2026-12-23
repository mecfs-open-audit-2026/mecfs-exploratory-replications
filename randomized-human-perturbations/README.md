# Randomized Human Perturbations and Intervention Benchmarks

> **Research use only — not clinical advice:** Exploratory trial re-analyses and perturbation checks only; not medical advice.

**Status:** **Benchmark** | **Kind of evidence:** Re-analyses of published human randomized intervention, sleep-loss, and clinical-trial benchmark summaries | **Sample sizes on this page:** 53 sleep-loss participants (Stockholm) plus published trial summaries across six intervention benchmarks | **Seen in a second dataset in this repository:** Not examined (benchmark comparisons across separate published studies; not clinical guidance)  
**Verdict summary (Benchmark):** *Mechanistic benchmarks — six public intervention checks constrain sleep-loss, IL-6, hidden-responder, autoantibody, acute-COVID, and renal-iron hypotheses; of 29 listed blinded Long COVID trials (no ME/CFS trial is in this table; not a complete census), 27 found no significant benefit on their main outcome (`PreVitaCOV` transient, < MCID).*
**Access:** 100% Public (OSF, Zenodo, ClinicalTrials.gov, GEO)  
**Sources:** [Wen 2026](https://www.nature.com/articles/s41467-026-75661-x), [Pierson](https://pmc.ncbi.nlm.nih.gov/articles/PMC9700691/) (`Zenodo 7010937`), [RituxME](https://doi.org/10.1371/journal.pone.0307484.s004), [reCOVer](https://doi.org/10.1016/j.eclinm.2025.103358), [CounterCOVID](https://doi.org/10.1038/s41467-024-44986-w), [EFFECT-KTx](https://pubmed.ncbi.nlm.nih.gov/42733564/), `GSE252527`, `NCT05638633`.

## Summary

Observational ME/CFS and Long COVID studies often nominate causes—sleep loss, interleukin-6 inflammation, hidden responder subgroups, autoantibodies, or low iron—that require interventions to test. This module runs six public human perturbation checks alongside a cultured astrocyte-line retinoic-acid deposit and the late-2026 blinded trial record. Healthy sleep loss shifts thalamic connectivity opposite to ME/CFS claims, siltuximab's plasma rises track albumin, IV iron does not ease fatigue in kidney-transplant recipients, and of 29 listed blinded Long COVID trials (no ME/CFS trial is in this table; not a complete census), 27 found no significant benefit on their main outcome.

## Main findings

In healthy adults (Stockholm: 42 aged 20–30, 36 aged 65–75; Wen task fMRI with global signal regression), sleep loss lowered thalamo-sensorimotor connectivity—opposite to hyperconnectivity claimed in ME/CFS (analogy only). In Castleman disease, siltuximab's protein rises vanish minus albumin, and `IgG` fell as much as `IgA` (`IgA/IgG` 0.98), unlike Bergen's 10-person open daratumumab pilot. In RituxME 6-year follow-up (58/75 active, 54/74 placebo), active composite SD was smaller (Brown–Forsythe p = 0.21; MAD 0.60 both arms), giving no sign of a large hidden responder group independent of untreated courses, though Center 1 drives the gap (SD 1.09 vs 1.05) and benefit in patients who would otherwise worsen is not excluded.

In the 30-person post-COVID `reCOVer` trial (`bc007`/rovunaptabin), active drug beat saline on three unadjusted fatigue scales (`FSS` -0.43, Bell +7.5, FACIT +2.9) but not Chalder, DSQ-PEM, or walking; day-7 autoantibody loss was as common on saline (9/16) as on drug (7/14), and those 9 saline patients did not improve on `FSS` (6.32 to 6.47). In acute COVID-19 (`CounterCOVID`), baseline-adjusted `CD248/ANTXR2` was null for imatinib while tracking day-9 adverse status (including simple oxygen). Six renal trials achieved nearly equal hemoglobin (+0.15 g/dL, I² = 90%) and similar vitality—testing drug class, not anemia correction—while `EFFECT-KTx` IV iron raised hemoglobin +1.1 g/dL without fatigue gain. Contextually, across human cohorts retinoic acid does not consistently raise `UGP2` (8-cohort pool excluding `GSE252527`: -0.239, p = 0.16; 9-cohort pool: -0.158, p = 0.31; drops in striated cardiomyocytes `GSE176303` -0.965, p = 0.027); in `GSE252527` (immortalised human astrocyte lines in culture, three cultures per arm at 48 h, the only time point), treatment annotations and expression data appear opposite across 9 of 11 pre-chosen RAR targets (`CRABP2` opposite), and analysed with opposite labelling (our inference; -0.44 under deposited labels), `UGP2` was about 1.4-fold higher (`+0.443`, samples re-labelled by response genes, opposite to the record's annotation; -0.44 under deposited labels)—a size shared by ~30.6% of expressed genes, with glycogen-synthesis genes not shifted as a set (p = 0.09; see [`../ugp2-nt5c2-muscle-splicing/`](../ugp2-nt5c2-muscle-splicing/))—while of 29 listed blinded Long COVID trials (`N = 4,244`, companion repo; no ME/CFS trial is in this table and this is not a complete census), 27 found no significant benefit on their main outcome (`PreVitaCOV` prednisolone Day-28 -1.4 [-2.5, -0.4], < 3.0-point MCID, no significant difference at Days 60/180).

| Check | Source (N) | Key Finding | Scope Limit |
|---|---|---|---|
| `thalamus` | Stockholm (78), Wen (151), eye (131) | Lowers sensorimotor (-0.036, -0.047) | Healthy adults; Stockholm null (53) |
| `siltuximab` | iMCD (71), COVACTA, Bergen (10) | Minus albumin +0.034; `IgA/IgM` 0.815 | `IgG` falls with `IgA`; IL-6 iMCD |
| `rituxme` | RituxME 6-yr (112/151) | SD 1.038 vs 1.595 (p = 0.21) | Center 1 drives gap; 54/74 placebo |
| `bc007` | reCOVer post-COVID (30) | Drug beat saline (3 scales); 9/16 saline loss | Saline loss observational |
| `imatinib` | CounterCOVID (318 / 162 pairs) | Adj `CD248/ANTXR2` -0.091 (p = 0.16); OR 2.59 | Acute hospitalized COVID-19 |
| `iron` | 6 CKD (6,473 VT); EFFECT-KTx | HIF-PHI ≈ ESA (-0.59); IV iron -0.03 SD | Renal cohorts; not ME/CFS |
| `ATRA` & RCTs | `GSE252527`; 29 listed blinded Long COVID RCTs | 8-coh RAR `UGP2` -0.239 (9-coh -0.158); `GSE252527` +0.443 (re-labelled; -0.44 as deposited); 27/29 found no sig. benefit | Ordinary shift (30.6% of genes; set p = 0.09); drops in heart muscle; no ME/CFS trial in table, not a complete census |

## What holds up and limits

Credit Stockholm (null in 53 participants), `reCOVer` (visit-level autoantibody plots), and `PreVitaCOV` (intact blinding, Day-60/180 convergence). None of the six checks tests chronic ME/CFS therapy; controlled-access CycloME scaling and the 1,188-assay CounterCOVID projection are omitted. A second internal statistical check re-derived the six core public trial/perturbation checks (`thalamus`, `siltuximab`, `rituxme`, `bc007`, `imatinib`, `iron`) and re-derived `GSE252527` from the count table (confirming the label-expression discrepancy and ordinary `UGP2` shift); the other 8 RAR cohorts and 29-trial ledger were not externally re-run.

## Open questions / next checks

1. Does `ATRA` or `PPARA` modulation shift `UGP2` allele-specifically (`rs6742187`) in primary astrocytes and primary myotubes?
2. Do larger blinded trials replicate rovunaptabin's fatigue gains beyond autoantibody fluctuation?
3. Can biomarker-stratified designs sustain gains beyond `PreVitaCOV`'s sub-MCID Day-28 shift?

## Reproduce

```bash
python reproduce.py --check rituxme|siltuximab|imatinib|iron --data-dir ./tmp_data --download
```

Runs in ~15–60 s. Local-file flags, tables, `GSE252527`, and the 29-trial ledger are in [DETAILS.md](DETAILS.md).
