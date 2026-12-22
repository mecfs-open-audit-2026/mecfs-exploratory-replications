# Skeletal Muscle `UGP2`, `NT5C2`, and `CSE1L` Splicing, Regulatory, and Perturbation Audit

> **Research use only — not clinical advice:** Exploratory research hypotheses only; not medical advice, diagnoses, or treatments.

**Verdict / Evidence strength:** **Nominal biopsy shift only — germline splicing mechanism unsupported in living biopsies; perturbation leads need lab testing.** Two overlapping estimates of the longer `UGP2` share are nominally lower in the sole open ME/CFS biopsy cohort (n = 25), yet the risk-controlled exon does not differ, and `WASF3` RNA does not test published protein findings.  
**Access:** Public GEO/SRA RNA-seq, GTEx v10/v11, SingleBrain, DecodeME, and PRIDE summaries only (zero controlled-access data).  
**Sources:** Walitt (`GSE245661`), 21 muscle/cell GEO cohorts, `GSE252527`, `GSE293840`, `PXD083307`, [Huang (2026)](https://doi.org/10.5281/zenodo.24772218), DecodeME, SingleBrain, GTEx ([`DETAILS.md`](DETAILS.md)).

## Summary

We analyzed raw RNA-seq splice junctions, genetic variants, cell perturbations, and protein models around `UGP2` (an enzyme supplying sugar-nucleotides for glycogen storage), `NT5C2`, and `CSE1L` in human skeletal muscle and brain astrocytes. In the only open ME/CFS muscle biopsy dataset (13 patients vs. 12 controls), the longer `UGP2` share is nominally lower, yet the 61-base-pair exon controlled by the risk variant does not differ, so those biopsies do not support the genetic splicing mechanism and require independent replication. Across astrocytes and muscle, `UGP2` tracks glycogen metabolism rather than cancer glycosylation, and retinoic acid raises `UGP2` and glycogen-storage genes in living human astrocytes. Independently, `CSE1L` converges across muscle-fiber genetics and blood cell-free RNA while rising slightly in living ME/CFS muscle alongside oxidative-stress genes.

## Main findings

Raw-read scanning across 748 public RNA-seq libraries shows 100% allele-specific splice-donor loss at `2p15` `rs6546029` (16,689 A vs. 0 G reads). In NIH biopsies (`GSE245661`, n = 25), two overlapping estimates of the 508-aa `UGP2` share are nominally lower, while direct inclusion of the 61-bp exon-2 cassette controlled by `rs6546029` does not differ (9.40% vs. 8.56%, p = 0.62), giving no support to the germline splicing mechanism. No similar fall is seen across 14 other in vivo muscle cohorts (n = 576; intervals for smaller cohorts still include -6.9 points), whereas glucocorticoids and 3-hour glycogen-depleting running raise the 508-aa share.

At `2p15`, a shared genetic signal links lower `UGP2` RNA in astrocytes and muscle splicing (`rs6546029` null in AoU EUR and EstBB); conditional analysis with `rs11677338` is suggestive of two signals (`SuSiE n_cs = 0`). Across four candidate downstream `UGP2` branches, glycogen metabolism is selectively enriched in human astrocytes and muscle, whereas `DepMap` cancer-cell hits reflect ER N-glycosylation and glycosphingolipid artifacts and 0/5 modalities support a `UGP2–FKTN` matriglycan pathway.

`Borzoi` mutagenesis identifies a hormone-receptor `AGGTCA` switch at `rs6742187` (`UGP2` Hap B), a `TFAP2A/C` promoter hit at `rs6710763` (Hap A), and a `CSE1L` promoter signal at `rs2252259` 30× stronger than `ARFGEF2`. In living astrocytes (`GSE252527`, after correcting a GEO label swap verified on 5/5 RAR targets), 1 µM `ATRA` raises `UGP2` and glycogen-anabolism genes (`PPP1R3C`, `PGM1`, `AGL`), lowers `PYGB`, and spares `SLC2A1`, unlike fasting-like `PPARA` suppression and `LXR`/`RXR`/`NR2F2` failures. Huang (Dec 2026) independently converges on `CSE1L` in myofibers (`ARFGEF2` null) and plasma cfRNA (`GSE293840`), whereas NIH muscle `CSE1L` rises slightly alongside `KEAP1`/`CHAC1`/`NQO1` oxidative-stress genes.

| Axis | Headline public result | Calibration & caveat |
|---|---|---|
| NIH muscle `UGP2` (`GSE245661`) | 508-aa -6.9 pp (CI -11.0 to -2.7, p = 0.0028); `Salmon` M1 0.0063 / M2 0.033 | Nominal, not confirmed: FDR 0.22–0.47 (panel) & 0.26 (139 controls); exon-2 p = 0.62 |
| `2p15` RNA & 4 branches | Astrocyte (`H4 0.983`) & muscle (0.980); glycogen wins (`P_perm 0.0020`, `GYS1 +0.758`) | `SuSiE n_cs = 0`; glycogen unmeasured (`UDP-hexose` null, p = 0.84); 0/5 matriglycan |
| Astrocyte `ATRA` (`GSE252527`) | 1 µM `ATRA` raises `UGP2` (+0.443, p = 0.0076) & `PPP1R3C` (+1.015), lowers `PYGB` | GEO swap caught on 5/5 RAR targets; `ATRA` raises `DDIT4`; `PPARA`/`LXR`/`RXR`/`NR2F2` fail |
| `Boltz-2` `UGP2` & `FKTN` | 0/10 metabolites outside `UGP2` cleft (508-aa = 497-aa); `FKTN` `FAD`/`FMN`, `uridine` | 3-seed computational models (not experimental binding); `citicoline` orthosteric warning |
| `20q13.13 CSE1L` | Huang myofiber (IIa 0.650, I 0.561); Ithaca cfRNA -0.312 (BH 0.0051; 5-cell p = 6.5e-4) | NIH muscle `CSE1L` UP (+0.160, p = 0.047, non-disuse Z = +2.86, `NRF2` rho = +0.698) |
| `WASF3`/`XBP1s`/`HSPA5` | `WASF3` (+0.25, CI -0.13 to +0.63) & `XBP1s` (13 reads, OR 0.68) NS; `HSPA5` -0.163 | Does not test 2023 *PNAS* `WASF3` protein; lower `HSPA5` (FDR 0.53) matches lower BiP |

## What holds up and limits

Credit belongs to Walitt (2024), Huang (Dec 2026), and Wang (*PNAS* 2023). `GSE245661` (n = 25) is the sole open ME/CFS muscle RNA-seq cohort, quality-flagged libraries were excluded in a sensitivity analysis without changing qualitative results, both `UGP2` 508-aa and `VGLL2` exon-3 skipping (p = 0.020, FDR 0.14) are nominal, and independent biopsy replication is mandatory. `UGP2` colocalizations measure RNA rather than glycogen, `WASF3` RNA does not test post-transcriptional protein control, `HSPA5` RNA matches lower BiP protein, and `Borzoi`/`Boltz-2`/ASO outputs are computational hypotheses (`PXD083307` baseline controls carry a batch-timing caveat).

## Open questions and next checks

1. Do independent ME/CFS or long-COVID biopsies replicate a lower `UGP2` 508-aa share by proteomics or RT-qPCR?
2. Do selective retinoids raise `UGP2` and glycogen storage in `rs6742187` `C/C` vs. `T/T` astrocytes without inducing `DDIT4`?
3. Do `CSE1L` `rs2252259-G` carriers show blunted `CSE1L`/`XPO1` or steeper `NQO1`/`CHAC1` shifts in living muscle?

## Reproduce

Runs in ~5 s (`--download` fetches `GSE245661`/`GSE224900`, or offline on `data/`). Extended tables: [`DETAILS.md`](DETAILS.md).

```bash
python reproduce.py --download   # or offline: python reproduce.py
```
