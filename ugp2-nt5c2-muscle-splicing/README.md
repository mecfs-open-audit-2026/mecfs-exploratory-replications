# Skeletal Muscle `UGP2`, `NT5C2`, `CSE1L`, and `NRF2` Perturbation Audit

> **Research use only — not clinical advice:** Exploratory research hypotheses only; not medical advice, diagnoses, or treatments.

**Verdict / Evidence strength:** **Nominal biopsy shift and narrowed perturbation leads — NIH splicing does not support the germline mechanism, `NQO1` reduction separates ME/CFS and Post-COVID from 20 of 24 other muscle disorders, non-electrophilic `KEAP1` blockers cut electrophile stress yet fail to raise `UGP2`, and 0 of 31 striated-muscle pathways cleanly raise `UGP2` + glycogen.**  
**Access:** Public GEO/SRA, ChIP-Atlas/ENCODE, GTEx, SingleBrain, DecodeME, Replogle Perturb-seq, and PRIDE summaries (zero controlled-access data).  
**Sources:** `GSE245661`, 7 exercise & 24 muscle-pathology cohorts, `GSE229914`, `GSE330151`, `GSE354488`, `GSE165963`, `GSE282850`, `GSE252527`, `GSE301755`, `GSE176303`, `GSE137129`, `GSE290584`, `GSE262158`, `GSE306153`, `GSE293840`, [Huang (2026)](https://doi.org/10.5281/zenodo.24772218) ([`DETAILS.md`](DETAILS.md)).

## Summary

We audited RNA splicing, genetic variants, receptor binding maps, human exercise/disease muscle biopsies, and cell perturbations around `UGP2`, `NT5C2`, `CSE1L`, and `NRF2` redox regulators. In the sole open ME/CFS biopsy cohort (13 vs. 12), the longer `UGP2` share is nominally lower, yet the risk-controlled 61-bp exon does not differ. Against 7 exercise cohorts and 24 muscle disorders, `CSE1L` and `KPNB1` are normal 24-hour recovery genes, whereas lower `NQO1` separates living ME/CFS and Post-COVID muscle from 20 of 24 other muscle pathologies where `NQO1` rises. Retinoids fail to raise `UGP2` across 9 human cohorts (dropping in heart-muscle cells), non-electrophilic `KEAP1` blockers remove the off-target `CHAC1`/`DDIT3` electrophile cliff yet still lower `UGP2` under `KI696`, and 0 of 31 striated-muscle pathways cleanly raise `UGP2` + glycogen without trade-offs.

## Main findings

Across 748 RNA-seq runs, `rs6546029` causes 100% allele-specific splice-donor loss (16,689 A vs. 0 G reads). In NIH biopsies (`GSE245661`, n = 25), two overlapping 508-aa `UGP2` shares are nominally lower, while direct inclusion of the risk-controlled exon-2 cassette does not differ (9.40% vs. 8.56%, p = 0.62); 14 other biopsy cohorts (n = 576) show no similar fall (smaller intervals include -6.9 pp), whereas steroids and 3-hour running raise it. At `2p15`, risk variants align with `UGP2` RNA in astrocytes and muscle (`SuSiE n_cs = 0`), glycogen dominates in vivo over cancer-cell glycosylation, and 0/5 modalities support a `UGP2`–`FKTN` matriglycan pathway.

Across 9 RAR-engaged human cohorts (`DHRS3` up 9/9), `UGP2` is null overall (re = -0.158, p = 0.31, I² = 96.9%; 4 independent neural cohorts excl. `GSE252527`: -0.299, p = 0.36) and drops in human iPSC-cardiomyocytes (`GSE176303` `AM80` -0.965, p = 0.027, abolished by `siRARA`). In `GSE252527` astrocytes, the deposited sample labels appear inverted relative to five canonical retinoic-acid target genes—with the deposited labels, the `UGP2` direction is opposite (an independent check is pending; sample counts omitted). Across 275 ChIP-seq datasets, 0/275 bind `rs6742187` (`chr2:63,764,825`, `EH38E2003247`), while strong `RARA`/`RXRA`/`PPARA`/`NR2F1`/`NR2F2`/`NCOR1` binding sits at the `UGP2` promoter (`rs6546029`/`rs6710763`) and intron 1. In a 17-cohort (`31`-arm) striated-muscle screen, **0 of 31 pathways cleanly raise both `UGP2` and glycogen synthesis without trade-offs**: glucocorticoids raise `UGP2` (+0.61 to +1.64) alongside atrophy ligases and `DDIT4`/`CHAC1`; `ESRRA/ESRRG` knockout collapses `UGP2` (-1.26, p = 5.8e-4) yet `ESRRG` overexpression lowers `UGP2` (-0.69); `AICAR` raises `UGP2` (+0.30, p = 0.037), `PGM1`, `GBE1`, and `FKTN` while repressing `PPP1R3C` (-1.53) and `GYS1` (-0.62); metformin, `PPARD`/`PPARG`, `NAD+` precursors, and training are null.

Across 7 paired human vastus lateralis exercise cohorts (32 arms), `CSE1L` (+0.195, p = 1.7e-8, 5/5) and `KPNB1` (+0.331, p = 1.3e-21, 5/5) are strictly 24 h late-recovery genes (silent 0–4 h), while healthy recovery lowers `KEAP1` (-0.114, p = 0.036) and clears `CHAC1` by 24 h after endurance/sprint work (+0.146, p = 0.50). Across 24 other human muscle pathology cohorts (9 classes), 0 of 24 match all 5 NIH ME/CFS genes (`CSE1L` up, `UGP2` down, `KEAP1` up, `NQO1` down, `CHAC1` up): `UGP2`, `KEAP1`, and `CHAC1` overlap bed rest/sepsis, whereas **lower `NQO1`** separates ME/CFS (-0.563, p = 0.022) and Post-COVID (`Aschman` -0.932, p = 0.036) from 20 of 24 other pathologies (+0.235, p = 3.1e-4). Across 6 `CSE1L` KD cohorts, depletion drops core ARE redox enzymes (`SLC7A11` -0.484, p = 2.4e-12; reversed by vascular `siNFE2L2` raising `CSE1L` +0.375). Direct dosing of electrophilic `CDDO-2P-Im` inside `KEAP1`-KO cells (`GSE229914`) spikes `CHAC1` (+4.35) and `DDIT3` (+4.36), confirming off-target electrophilic stress; non-electrophilic `KEAP1` blockade (`KI696`/`HPPE`/KO, 7 arms vs 13 high-dose electrophiles) cuts `DDIT3` (p = 3.1e-4) and `ISR4` (p = 0.0064) and raises `PRDX6` (+0.31) and `FKTN` (+0.21), yet `KI696` still lowers `UGP2` (-0.59) and fails global muscle-core reversal (0/8 for clinical `NRF2` drugs too).

| Axis | Headline public result | Calibration & caveat |
|---|---|---|
| NIH muscle `UGP2` | 508-aa -6.9 pp (p = 0.0028); `Salmon` M1 0.0063 / M2 0.033 | Nominal: FDR 0.22–0.47 (panel), 0.26 (139); exon-2 p = 0.62 |
| Exercise & 24 diseases | `CSE1L`/`KPNB1` 24 h recovery; 0/24 match 5 NIH genes | `NQO1` drops in ME/LC vs +0.235 (p = 3.1e-4) in 20/24 other diseases |
| Striated `UGP2` (31 arms) | 0/31 clean wins (steroids +0.61–+1.64; `AICAR` +0.30; `ERR` dKO -1.26) | Every activator carries atrophy or `PPP1R3C`/`GYS1` trade-offs; RAR null |
| `CSE1L` (6 KD cohorts) | 6/6 drop core ARE redox (`SLC7A11` -0.484), spike `HMOX1`/`KPNA4` | Phenocopied by `KPNB1` KD; `siNFE2L2` raises `CSE1L` (+0.375) |
| `KEAP1` PPI vs elec. | `KEAP1`-KO `CDDO-2P-Im` spikes `CHAC1` +4.35; `KI696`/KO cuts `DDIT3` (3.1e-4) | Raises `PRDX6`/`FKTN`, yet `KI696` drops `UGP2` (-0.59); 0/8 core reversal |
| ChIP, `Boltz-2`, `WASF3` | 0/275 ChIP at `rs6742187`; 0/10 `Boltz-2` outside cleft; `WASF3` NS | `SuSiE n_cs = 0`; `WASF3` protein untested; `HSPA5` -0.16 matches BiP |

## What holds up and limits

Credit Walitt (2024), Huang (2026), Wang (*PNAS* 2023), and Perenthaler (2020). `GSE245661` (n = 25) is the sole open biopsy cohort (quality-flagged libraries excluded in sensitivity without changing results; independent replication is mandatory). Public GEO still lacks primary human skeletal myotube RNA-seq for RAR agonists or non-electrophilic `KI696`-class `KEAP1` PPI inhibitors and lacks muscle/astrocyte NR ChIP-seq (plus any human `RXRG` ChIP-seq); `GSE137129` is small (`PAX6` shift in `NSC KI`), and the `GSE252527` label question awaits independent review. Independent review audited the NIH `UGP2` junction table and `WASF3`/`HSPA5`; raw reads, colocs, computational models, and the Stage 21–22 multi-cohort exercise, 24-disease, `ATRA`, `CSE1L`, `KEAP1` PPI/`NRF2`, and 31-arm striated-muscle `UGP2` screens have **not yet been checked by an independent external auditor**.

## Open questions and next checks

1. Do independent ME/CFS biopsies replicate lower `UGP2` 508-aa share and failed `NQO1` induction alongside nuclear `NRF2` / `KEAP1` protein localization?
2. Does a non-electrophilic `KEAP1` PPI inhibitor (`KI696`-class) restore `NQO1`/`PRDX6`/`FKTN` in primary human skeletal myotubes without `CHAC1`/`DDIT3` induction or `UGP2` loss?
3. Can sequential `AMPK` priming (`UGP2`/`PGM1`/`FKTN` up) plus post-exertion insulin (`PPP1R3C` up) or a dissociated glucocorticoid-receptor modulator raise `UGP2` + glycogen in human myotubes without atrophy ligases?
4. Does partial `CSE1L` KD reduce nuclear `NRF2` at `NQO1`/`TXNRD1`/`SLC7A11` while sparing `HMOX1`/`FTH1`?

## Reproduce

Runs in ~5 s (`--download` or offline on `data/`). Full tables: [`DETAILS.md`](DETAILS.md).

```bash
python reproduce.py --download   # or offline: python reproduce.py
```
