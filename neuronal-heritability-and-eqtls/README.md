# Neuronal vs. Immune Open Chromatin, Classical HLA, Brain eQTLs, and Non-Replications

> **Research use only — not clinical advice:** Exploratory re-analyses of public summary statistics; not medical advice, diagnoses, or treatments.

**Status:** **Null check** | **Kind of evidence:** Public GWAS heritability partitioning across brain, immune, HLA, blood-brain-barrier, and mitochondrial annotations | **Sample sizes on this page:** Public DecodeME, MVP, FinnGen, EstBB, and All of Us summary statistics | **Seen in a second dataset in this repository:** Yes (across multi-biobank genetic summary datasets)  
**Verdict summary (Null check):** Unadjusted brain enrichment and autoimmune-scale immune exclusions hold; modest immune effects, residual brain specificity, and rare variants remain open.
**Access:** Public summary statistics only (zero controlled-access or participant-level data).  
**Sources:** [DecodeME](https://osf.io/rgqs3/), MVP (`GCST90479178`), [FinnGen R13](https://www.finngen.fi/en/access_results), CATlas, Calderon (`GSE118189`), [SingleBrain](https://doi.org/10.5281/zenodo.14908182), Western (2024), HEAL2, Lammi (2025) ([`DETAILS.md`](DETAILS.md)).

## Summary

Prior DecodeME work showed inherited ME/CFS risk is enriched near brain-expressed genes. Here we test whether inherited risk also enriches in resting or stimulated immune-cell regulatory DNA, classical HLA immune genes, brainstem or blood–brain barrier cells, brain gene-expression variants, or published candidate genes. Across public biobanks, unadjusted risk leans toward brain cells and falls far below autoimmune diseases in activated immune DNA, while major HLA effects, rare `AFG3L2`, Long COVID `FOXP4`, and brainstem or barrier enrichment are not detected. Modest immune genetic effects, rare variants, and acquired immune changes remain open.

## Main findings

Unadjusted ME/CFS heritability is enriched in neuronal open chromatin (+3.44 ± 1.06 in DecodeME plus US veterans) and sits near zero in resting immune chromatin (-0.49 ± 1.52, 95% CI -3.5 to +2.5). Autoimmune controls (RA, psoriasis, MS) reach 9.6–11.4× in resting immune DNA and 25–46× in narrow stimulated T/B peaks, where ME/CFS is negative (-7.32 ± 2.84; wide disjoint UB +3.91, infectious onset +2.17). Immune DNA open in both states sits near baseline (+1.25 DecodeME, +1.7 with veterans), and OneK1K shows no immune enrichment across 24 blood cell types, though an immune effect half the neuronal size is not excluded.

Inside the chromosome 6 MHC (25–35 Mb), ~0.6% (0.3%–1.0%) of heritability sits in the region with no detectable subtype difference. None of 61 imputed HLA alleles passes Bonferroni (common OR 0.91–1.12), no `C4` effect exceeds OR 1.08, and 0/37 viral signals colocalize. Norwegian alleles (`HLA-C*07:04`, `DQB1*03:03`) do not replicate at their published effect sizes in DecodeME (`DQB1*03:03` OR 1.038, upper limit 1.09 vs. published 1.5; smaller or ancestry-specific effects open), `HLA-C*03:03` is unreplicated, and DecodeME `DQA1*05:01` (Tables S7/S11) is probably a typing or missingness artifact (5.1% vs. 1.0% missingness).

Across 757 SingleBrain donors, 14 genes at 7 loci share signals without a significant neuronal excess over glia (OR = 1.77, p = 0.165) and no druggable target. Independent expression variants fail to track risk at `PEBP1`, `STAU1`, and CSF `EPHB1`, while methylation scans find 24 lead-linked rows at 9 loci without causality (`UGP2` Hap B fails HEIDI). External brainstem, dorsal root ganglion, and blood–brain barrier atlases yield zero false-discovery-rate (FDR) hits, non-UKB replication fails for `AFG3L2`, and the long-COVID `FOXP4` variant shows no ME/CFS association ([`../striatal-eccentric-msn-genetics/`](../striatal-eccentric-msn-genetics/)).

| Check | Key result | Interpretation |
|---|---|---|
| Open chromatin | `NEURON` +3.44 vs. `IMMUNE` -0.49 (CI -3.5, 2.5); `GAINED_2x` -7.32 | Leans neuronal; excludes autoimmune scale (9.6–11.4× resting; 25–46× narrow stimulated); ~2.6× open |
| `chr6` MHC, HLA, `C4` | ~0.6% `h²`; 1 CS (`H4C8`); 0/61 Bonf; `C4` <= 1.08 | No autoimmune-like HLA; `DQA1*05:01` likely missingness artifact |
| `OneK1K` & `mQTL`s | 0/24 immune FDR (1/28 coloc-testable); 24 mQTL rows | `6p22.2` suggestive only; median mQTL GWAS p = 2e-5; no causality |
| Brainstem, DRG, `GDF15`, BBB | 0 FDR across 9 external atlases & VINE-seq; 0/132 BBB MR | `GDF15` OR 0.86–1.19 & +0.37 SD open; `NOTCH3` uninformative |
| Non-replications & lookups | `AFG3L2` OR 0.95 (p = 0.60); `FOXP4` 0.96; `HEAL2` p = 0.084 | `AFG3L2` not replicated; long-COVID `FOXP4` shows no ME/CFS association; `HEAL2` rare variants untested |

## What holds up and limits

Credit belongs to DecodeME (2025), Maccallini (*Research Square*, 15 May 2026, doi:10.21203/rs.3.rs-9702020/v1), and Lee (June 2026). The "brain, not immune" contrast applies only to unadjusted GWASs: after linear removal of fibromyalgia, depression, and UK Biobank education (Loh 2018, `GCST90029013`), neuronal (+1.8 ± 2.5) and immune (-0.4 ± 3.2) enrichments carry no information either way, and UK Biobank participation alone shows neuronal enrichment (+4.24 ± 0.59). `HEAL2` (p = 0.084) does not test rare variants, most loci are untestable in OneK1K, and germline bounds do not address acquired immune changes. A second internal statistical check re-derived the open-chromatin enrichment and MHC/HLA bounds; `SingleBrain`/methylation colocalizations and external brainstem/barrier MAGMA runs were not externally re-run.

## Open questions and next checks

1. Does neuronal chromatin enrichment persist in large non-volunteer cohorts matched on education and pain?
2. Re-imputing `DQA1*05:01` on raw DecodeME genotypes with uniform call rates would directly resolve any residual MHC signal.
3. Larger stimulated immune eQTL maps and non-UKB sequencing are needed to bound modest immune and `HEAL2` effects.

## Reproduce

Missing public inputs exit cleanly with code 2 and upstream URLs. All URLs, dose checks, and per-check flags are in [`DETAILS.md`](DETAILS.md) (see [`../immune-complexes-and-genetics/`](../immune-complexes-and-genetics/)).

```bash
python reproduce.py --check all --data-dir /path/to/public_genetics_dir --live-finngen
```
