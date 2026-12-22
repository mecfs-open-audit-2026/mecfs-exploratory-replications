# Skeletal Muscle `UGP2`, `NT5C2`, `CSE1L`, and `NRF2` Perturbation Audit

> **Research use only — not clinical advice:** Exploratory research hypotheses only; not medical advice, diagnoses, or treatments.

**Verdict / Evidence strength:** **Nominal biopsy shift and narrowed perturbation leads — NIH biopsy splicing does not support the germline mechanism, retinoic acid fails to raise `UGP2` across 9 cohorts (dropping in cardiomyocytes via `RARA`), `CSE1L`–`NRF2` form a two-way loop, and clinical `NRF2` drugs fail calibrated ME/CFS muscle reversal.**  
**Access:** Public GEO/SRA, ChIP-Atlas/ENCODE, GTEx, SingleBrain, DecodeME, Replogle Perturb-seq, and PRIDE summaries (zero controlled-access data).  
**Sources:** `GSE245661`, 21 muscle/cell GEO cohorts, `GSE252527`, `GSE301755`, `GSE176303`, `GSE295225`, `GSE137129`, `GSE290584`, `GSE96852`, `GSE262158`, `GSE306153`, `GSE295444`, `GSE293840`, [Huang (2026)](https://doi.org/10.5281/zenodo.24772218) ([`DETAILS.md`](DETAILS.md)).

## Summary

We audited RNA splicing, genetic variants, nuclear-receptor binding maps, and cell perturbations around `UGP2` (a glycogen-building enzyme), `NT5C2`, `CSE1L`, and `NRF2` redox regulators. In the sole open ME/CFS biopsy cohort (13 vs. 12), the longer `UGP2` share is nominally lower, yet the 61-bp exon controlled by the risk variant does not differ, so biopsies do not support the genetic splicing mechanism. Across 9 human cohorts with active retinoic-acid signaling, `UGP2` is null overall—rising only as a delayed 48 h neural response while dropping in heart-muscle cells via `RARA`—and receptor binding sits at the `UGP2` promoter/intron 1 rather than the distal GWAS enhancer. Across 6 human knockdown cohorts, `CSE1L` loss lowers core antioxidant enzymes while raising iron-stress genes and transport feedback (working in reverse on `NRF2` knockdown), whereas clinical `NRF2` drugs spike `CHAC1` at higher doses and score 0/8 at reversing the ME/CFS muscle core.

## Main findings

Across 748 RNA-seq runs, `rs6546029` causes 100% allele-specific splice-donor loss (16,689 A vs. 0 G reads). In NIH biopsies (`GSE245661`, n = 25), two overlapping 508-aa `UGP2` shares are nominally lower, while direct inclusion of the risk-controlled exon-2 cassette does not differ (9.40% vs. 8.56%, p = 0.62); 14 other biopsy cohorts (n = 576) show no similar fall (smaller intervals include -6.9 pp), whereas steroids and 3-hour running raise it. At `2p15`, risk variants align with `UGP2` RNA in astrocytes and muscle (`SuSiE n_cs = 0`), glycogen dominates in vivo over cancer-cell glycosylation, and 0/5 modalities support a `UGP2`–`FKTN` matriglycan pathway.

Across 9 RAR-engaged human cohorts (`DHRS3` up 9/9), `UGP2` is null overall (re = -0.158, p = 0.31, I² = 96.9%): it rises only as a delayed 48 h response in neural stem cells/astrocytes (`GSE301755` `TTNPB` +0.41, `GSE252527` +0.44; flat at 6 h -0.04) and drops in human iPSC-cardiomyocytes (`GSE176303` `AM80` -0.965, p = 0.027, plus glycogen enzymes down, abolished by `siRARA`), giving no evidence for broad retinoid `UGP2` induction in muscle. Across 275 ChIP-seq datasets, 0/275 bind `rs6742187` (`chr2:63,764,825`, `EH38E2003247`), while strong `RARA`/`RXRA`/`PPARA`/`NR2F1`/`NR2F2`/`NCOR1` binding sits at the `UGP2` promoter (`rs6546029`/`rs6710763`) and intron 1. In `GSE137129` neural stem cells (`n = 2/arm`), `UGP2` KO lowers glycogen enzymes (-0.757, p = 0.021), activates ER/UPR (+1.144, p = 0.0016), and raises `CSE1L` (+0.449, auth FDR = 0.037), while partial short-isoform KI lowers `GYS1`/`NRF2_10` without UPR.

Huang (2026) highlights `CSE1L` in myofibers and cfRNA (`GSE293840`), whereas NIH muscle `CSE1L` rises slightly with `KEAP1`/`CHAC1`/`NQO1`. Across 6 `CSE1L` KD cohorts, depletion triggers transport feedback (`KPNA4`/`KPNA3`/`NFE2L2` up; `XPO1`/`KEAP1` down), spikes heme/iron genes (`HMOX1`/`FTH1`/`FTL`), and drops core ARE redox enzymes (`NQO1`/`TXNRD1`/`SLC7A11`/`PRDX1`/`SRXN1`/`GCLM`/`GCLC`) in 6/6 cohorts (`SLC7A11` -0.484, p = 2.4e-12; phenocopied by `KPNB1` KD); conversely, `siNFE2L2` in vascular cells (`GSE262158`) raises `CSE1L` (+0.375, p = 0.0036). Across 11 cohorts (+15 negative-control drugs), FDA `NRF2` activators (`omaveloxolone`, `DMF`/`MMF`/`DRF`, `sulforaphane`, `bardoxolone`) engage `NQO1`/`HMOX1` with a sharp `CHAC1` dose inversion (lower at low doses, spiking +0.45 to +4.55 at higher doses) and score 0/8 on calibrated NIH muscle-core reversal (emp p = 0.59–0.86) without rescuing `UGP2`/`CSE1L`/`FKTN`.

| Axis | Headline public result | Calibration & caveat |
|---|---|---|
| NIH muscle `UGP2` | 508-aa -6.9 pp (p = 0.0028); `Salmon` M1 0.0063 / M2 0.033 | Nominal: FDR 0.22–0.47 (panel), 0.26 (139); exon-2 p = 0.62 |
| ChIP & `UGP2` KO | 0/275 at `rs6742187` (promoter bound); NSC KO UPR +1.14 | `SuSiE n_cs = 0`; `UDP-hexose` null; 0/5 matriglycan; `n = 2/arm` |
| Retinoids (9 cohorts) | `UGP2` null (-0.158, p = 0.31); heart `AM80` -0.965 (`siRARA` rescues) | Delayed 48 h neural rise only (flat 6 h); no human myotube GEO |
| `CSE1L` (6 KD cohorts) | 6/6 drop core ARE redox (`SLC7A11` -0.484), spike `HMOX1`/`KPNA4` | Phenocopied by `KPNB1` KD; `siNFE2L2` raises `CSE1L` (+0.375) |
| FDA `NRF2` (11 cohorts) | `NQO1` +1.57; `CHAC1` down low-dose, spikes +0.45–+4.55 high-dose | 0/8 muscle-core reversal (emp p = 0.59–0.86); `UGP2`/`CSE1L`/`FKTN` null |
| `Boltz-2` & `WASF3` | 0/10 outside `UGP2` cleft; `WASF3` +0.25 & `XBP1s` NS; `HSPA5` -0.16 | Computational; `WASF3` protein untested; `HSPA5` matches BiP |

## What holds up and limits

Credit Walitt (2024), Huang (2026), Wang (*PNAS* 2023), and Perenthaler (2020). `GSE245661` (n = 25) is the sole open biopsy cohort (quality-flagged libraries excluded in sensitivity without changing results; independent replication is mandatory). Public GEO lacks `n >= 3` human primary skeletal myotube RNA-seq for RAR agonists or clinical `NRF2` activators and lacks muscle/astrocyte NR ChIP-seq (plus any human `RXRG` ChIP-seq); `GSE137129` has `n = 2/arm` (`PAX6` shift in `NSC KI`). Independent review audited the NIH `UGP2` junction table and `WASF3`/`HSPA5`; raw reads, colocs, computational models, and the multi-cohort `ATRA`/`CSE1L`/`NRF2` analyses were not externally re-run.

## Open questions and next checks

1. Do independent ME/CFS biopsies replicate a lower `UGP2` 508-aa share by proteomics or RT-qPCR?
2. Does `ATRA` or selective `RARA` agonism in primary human myotubes suppress `UGP2` via `RARA` (as in cardiomyocytes) or induce it (as in astrocytes)?
3. Does partial `CSE1L` KD reduce nuclear `NRF2` at `NQO1`/`TXNRD1`/`SLC7A11` while sparing `HMOX1`/`FTH1`?
4. In primary human myotubes, does low-dose `omaveloxolone` or `MMF` restore `NQO1` and lower `CHAC1` without `KEAP1` rebound?

## Reproduce

Runs in ~5 s (`--download` or offline on `data/`). Full tables: [`DETAILS.md`](DETAILS.md).

```bash
python reproduce.py --download   # or offline: python reproduce.py
```
