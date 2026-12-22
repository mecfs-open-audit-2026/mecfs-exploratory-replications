# Detailed Technical Supplement: Skeletal Muscle `UGP2`, `NT5C2`, and `CSE1L` Splicing, Regulatory, and Perturbation Audit

> **Research use only — not clinical advice:** All transcriptomic, splicing, sequence-to-function (`Borzoi`), 3D structural (`Boltz-2`, 3 seeds per construct; p-values reflect single-model seed reproducibility, not experimental binding), `Pangolin`/`SpliceAI`, and ASO window results below are preclinical computational and observational research hypotheses. Nothing here constitutes medical advice, diagnostic guidance, or treatment recommendations.

This supplement accompanies [README.md](README.md) and documents the complete multi-cohort tables, raw-read counts, perturbation screens, and sensitivity checks for `ugp2-nt5c2-muscle-splicing/`.

---

## 1. NIH Living Muscle Biopsy Audit (`GSE245661`, `n = 25`: 13 PI-ME/CFS vs 12 HV)

### 1.1 `UGP2` 508-aa Promoter P2 Share vs. Direct 61-bp Exon-2 Inclusion

- **Allele-specific splice-donor ablation at `rs6546029`:** Across 9 core in vivo muscle cohorts reproduced in `data/` (`n = 428` biopsies), `sra_junction_scan_v2.cpp` counts `9,766` `rs6546029-A` vs `0` `rs6546029-G` spliced Exon-2b exit reads (100.0%). Across the full 25-cohort scan (`748` libraries, `2.889 Tb`, including 15 in vivo biopsy cohorts `n = 601` plus 10 perturbation models), counts reach `16,689` A vs `0` G.
- **Two overlapping estimates of the 508-aa share (nominal, post-hoc selected; independent replication mandatory):**
  - *Raw-read junction scan (`psi_long_3iso`, cross-checked against HISAT2/STAR `r = 0.9179, p = 1.04e-10`):* `24.87% -> 18.00%` (**-6.9 percentage points, 95% CI -11.0 to -2.7**, Welch `p = 0.00279`, MWU `p = 0.00361`, permutation `p = 0.0017`). Cis-adjusted (`+PSI_ex2b + VPS54_dosage`): `β = -7.42%, OLS p = 0.000595, HC3 p = 0.00244` (`+TIN`: `-7.41%, OLS p = 0.000784`). In genetically identical `VPS54 CC` (`rs6546029 AA`) homozygotes (`n = 19`: 8 HV vs 11 ME): `30.03% -> 19.74%` (`-10.29%, Welch p = 0.00162, MWU p = 0.000503`). Quality-flagged libraries were excluded in a sensitivity analysis without changing the qualitative `UGP2` 508-aa estimate.
  - *Full 2-pass `STAR` + decoy-aware `Salmon` (`GENCODE v46`):* `ENST00000337130` (508-aa) transcript fraction drops `18.26% -> 14.14%` (**M1 `p = 0.0063`, panel FDR `0.22`** over 142 targeted tests; **M2 fuller model `p = 0.0325`, panel FDR `0.47`**; genome-wide null), alongside `STAR` total `UGP2` (`β_M1 = -0.232, P = 0.0094`) and reciprocal 497-aa fraction (`49.26% -> 53.72%, P_M1 = 0.0307`).
  - *Direct 61-bp exon-2 inclusion (`PSI_Exon2_61bp_Incl`):* **Null and slightly opposite (`9.40%` vs `8.56%`, `p = 0.62`, panel FDR `0.94`)**. Because exon-2 inclusion is the specific cassette event controlled by `rs6546029`, this null removes support from the biopsy for the germline splicing mechanism.
  - *300-gene matched autosomal dual-promoter control (apples-to-apples, no cis adjustment):* `UGP2` ranks 1st of 139 expressed controls by p-value (2nd by rank test; controls median `ΔPSI = -0.11%`; **BH FDR `0.26` OLS / `0.52` Welch across 139**; in the 37-gene high-depth tier, BH FDR `0.07` OLS / `0.14` Welch).
- **Companion `VGLL2` (`6q22.1`) biopsy check:** In-vivo Exon-3 skipping is nominal, not confirmed (`1.70×`, `p = 0.020`, panel FDR `0.14`).

### 1.2 `WASF3`, `XBP1s`, and `HSPA5` (`BiP`) Check in `GSE245661`

- **`WASF3` RNA:** Unadjusted `GSE245661` estimate `+0.25 log2` (`95% CI -0.13 to +0.63`; `+0.203, p = 0.242` in live GEO counts) correlates strongly negatively with Type I oxidative fiber fraction (`MYH7 / [MYH7+MYH2+MYH1]`, `Spearman rho = -0.637, p = 0.00062`), attenuating to `+0.017 (p = 0.890)` upon fiber adjustment (`raw junction RPM -0.074, p = 0.503`). *Caveat:* Wang et al. (*PNAS* 2023, `10.1073/pnas.2302738120`) measured `WASF3` **protein** and discussed post-transcriptional control; RNA does not test that protein finding.
- **`XBP1s` 26-nt excision:** Rests on only `13` total spliced reads (`2.51%` [6/239] vs `3.66%` [7/191], **`OR = 0.68, 95% CI 0.18–2.40`**, Fisher `p = 0.576`, Welch `p = 0.697`) — no significant difference, wide interval.
- **`HSPA5` (`BiP`):** Nominally lower (`-0.163 log2`, Welch `p = 0.0084`, **genome-wide FDR `0.53`**; raw junction `-0.281, p = 0.063`) — the **same direction** as the lower BiP protein reported in Wang et al. (*PNAS* 2023, framed there as ER stress response failure).

---

## 2. Extended 15-Cohort In Vivo Muscle Atlas (`n = 601`: 25 NIH + 576 Non-ME/CFS) and Upstream Regulators

No similar fall in `UGP2` 508-aa share is detected across **14 non-ME/CFS in vivo human muscle biopsy cohorts (`n = 576`)**, though confidence intervals for the smaller cohorts (aging, bed rest, mitochondrial myopathy) remain wide enough to include a 6.9-point shift:

- **Core 8 non-ME/CFS in vivo cohorts in `data/` (`n = 403`):** 5-week strict bed rest `GSE186045` (`+0.47%, p = 0.93`), aging `GSE144304` (`-1.74%, p = 0.59`), sarcopenic frailty (`+0.39%, p = 0.89`), heart failure `GSE262824` (`+0.13%, p = 0.96`), obesity `GSE231509` (`+1.25%, p = 0.59`), T2D (`+2.42%, p = 0.31`), critical limb ischemia `GSE120642` (`+1.74%, p = 0.54`), and primary mitochondrial myopathy `GSE129811` (`37.50% -> 45.08%, +7.58%`).
- **Additional 5 in vivo biopsy cohorts (`n = 137`) + 2 human muscle perturbation models:**
  1. **Glucocorticoid (`NR3C1`) activation:** `Methylprednisolone` 6h in primary human muscle cells (`GSE112101`, small donor panel, consistent across all donors) surges Promoter P2 `4.17×` (`+2.059 log2, paired p = 0.00076`, `PSI_full +18.35%, p = 0.012`) while P1 stays flat (`+0.042, p = 0.74`). Replicates in vivo in a double-blind crossover `Prednisone` RCT (`GSE220158`, `n = 11` paired: `22.11% -> 34.86%, +12.75%, paired p = 0.025`).
  2. **Prolonged glycogen depletion (`3h` run, `GSE273041`, `n = 60` paired):** Raises `PSI_full` `+7.35%` (`26.11% -> 33.46%` at 2h recovery, `paired p = 1.72e-6`; similar in high-carb `+7.25%` and keto `+7.44%`; resting keto flat `+1.74%, p = 0.39`), suppresses `RBM38` (`-0.759 log2, p = 1.3e-4`), and excises the `NT5C2` poison exon `-34.71%` (`50.39% -> 15.68%, p = 6.5e-9`).
  3. **Viral/inflammatory myopathy & regeneration:** COVID-19 myopathy (`GSE260786`, `+Cis p = 0.67`), dermatomyositis (`p = 0.39`), and CKD/dialysis (`GSE157712`, `n = 18`, `-0.18%, p = 0.93`) do not lower P2; myositis (`GSE102138`, IBM `+13.65%, p = 0.042`) rises with regeneration (`MYH3 rho = +0.906, p = 1.2e-9`; 14-cohort meta `n = 565` `MYH3 Z = +7.96`). Direct `IFN-β` in 3D human muscle (`GSE243339`) raises P2 (`36.24% -> 42.45%, Fisher p = 0.024`).
- **Pan-cohort upstream regulators:** 9-cohort (`n = 428`) raw-probe FE meta on `log2(P2/P1)`: `RBM38` (`Z = -7.10, p = 1.3e-12`; 14-cohort `n = 565`: `Z = -9.34`), `STBD1` (`-5.54`), `PRKAA2` (`+5.22`). 6-cohort (`n = 234`) full-transcriptome meta: `PPARD` (`Z = -9.77`; `+RPLP0 -5.24`), `RBM38` (`-5.67`), `STBD1` (`-3.90`), `PYGM` (`-6.03`) negative; `PRKAA1` (`+5.29`), `PRKAA2` (`+4.49`), `PPP1R3A` (`+5.80`), `GBE1` (`+5.02`) positive.
- **Metformin bed-rest recovery (`GSE224900` RCT, `n = 102`):** Placebo rebounds on `UGP2` (`+0.467 log2`) and `PPARGC1A` (`+0.609`) during 7d recovery after 5d bed rest; Metformin shows flat `UGP2` (`-0.007`; 7d Met−Pla `-0.344, Welch p = 0.067`) and halved `PPARGC1A` rebound (`+0.306`).
- **Core human perturbation splicing checks (`89` runs in `data/`):** `LHCN-M2` myogenesis (`GSE282850`, `n = 15`) lowers P2 (`62.95% -> 41.96%, p = 1.1e-4`), palmitate is null (`p = 0.67`), acute `AICAR` `-6.93% (p = 0.12)`. Human cardiomyocytes (`GSE160987`, 32 runs): 28d `AICAR` raises P2 (`+6.88%, Fisher p = 0.0052, Welch p = 0.26`), reversed by PPARδ agonist `GW0742` (`-8.18%, Fisher p = 1.8e-4, Welch p = 0.088`). `oeRBM38` (`GSE253253`, `n = 6`) doubles Exon-2b inclusion (`5.02% -> 9.29%, Welch p = 0.014`) without repressing P2 (`p = 0.58`). Muscle `NR` RCT (`GSE133261`, `n = 36`, shallow 75-bp SE): null (`+3.30%, p = 0.35`).
- **`NT5C2` AS-NMD & `10q24.32` coloc:** 5-week bed rest (`GSE186045`) lowers `NT5C2` poison-exon PSI `-15.15%` (`57.31% -> 42.16%, paired p = 0.013`), blocked by exercise (`+0.79%, p = 0.93`); 24h resistance exercise (`GSE252357`) raises `UGP2_long / NT5C2` (`DiD = +1.333, p = 1.5e-4`). DecodeME Signal 1 (`rs5011520-G`) colocalizes with GTEx muscle 5' splicing (`PP.H4 = 0.701` ME+MVP / `0.841` GWAS1) and `NT5C2-219` (`0.688`/`0.828`), replicated via `rs10430665` (`+7.06%/allele, p = 0.013`); the internal poison exon has no muscle cis-sQTL (`p = 0.20`) and distinct blood haplotype (`PP.H3 = 0.907`). Signal 2 (`rs1630303-G`) colocalizes with whole-blood `CNNM2` eQTL (`PP.H4 = 0.966`).

---

## 3. Shared Genetic Signal for `UGP2` RNA in Astrocytes and Muscle, 4-Branch Biochemical Decision, and `0/5` Matriglycan Falsification

- **Shared `2p15` RNA cis-QTL architecture (not directly measuring glycogen):** `rs6546029-G` (mutating `-2` of the 61-bp 5'-UTR exon `CAG|GTGGGT -> CGG|GTGGGT`, `MaxEntScan 8.56 -> 6.14`, `SpliceAI DS_DG = 0.54`, creating an `HNRNPH1/F` G-run) colocalizes between ME/CFS and skeletal muscle `UGP2` sQTL (`PP.H4 = 0.980`, `NES = -1.112, p = 3.8e-158`) and SingleBrain astrocyte (`PP.H4 = 0.983`, `beta = -0.197, p = 3.3e-14`) and inhibitory neuron (`0.978`, `-0.236, p = 9.5e-23`) total `UGP2` eQTLs (`Astrocyte ↔ Muscle PP.H4 = 0.994, HEIDI = 0.953`). Total `UGP2` drops across 6/6 GTEx brain tissues yet rises in Whole Blood (`+0.067, p = 2.0e-6`), arguing against constitutive NMD and pointing toward glial-enhancer / EMATS transcriptional coupling. In DecodeME, `rs6546029-G` is enriched in infectious onset (`Z = +4.87` vs non-infectious `+1.18`, `P_diff = 0.036`) and already operates in fetal neocortex (`Walker 2019 H4 = 0.961`). As detailed in [`../striatal-eccentric-msn-genetics/DETAILS.md`](../striatal-eccentric-msn-genetics/DETAILS.md), 2-SNP COJO with upstream `rs11677338-T` (`5/5 +++++`, `P = 2.54e-6`) is suggestive of two nested signals, but `SuSiE` does not separate them (`n_cs = 0` on all 7 outcomes). `rs6546029` sits in `r² = 0.69` LD with Watanabe (2022) insomnia lead `rs12713498`.
- **4-Branch downstream decision matrix (`UGP2` and `FKTN` strictly excluded from all pathway tests):**

| Downstream `UGP2` Branch | `DepMap 26Q1` cancer lines | Rare (UKB+AoU) & `MAGMA` GWAS | Human brain astrocyte specificity (`Siletti` Astro vs Neuron) | Muscle & metabolomics check | Verdict |
|---|---|---|---|---|---|
| **Branch 1: ER N-Glycosylation / CDG-I (24 genes)** | Dominant (`PGM3 q = 2.1e-36`, `PMM2`, `ALG6/8`) | Null (`LoF p = 0.49`, subtracted ME/CFS GWAS `P = 0.39`) | Null / housekeeping (`-0.057 log2FC, p = 0.59`; `PGM3/PMM2/ALG6/8` brain `rho = 0.005–0.048`) | Muscle null (`p = 0.86`, `rho = +0.027`); blood `GlcNAc-Asn P = 0.48`, `mannose P = 0.37` | Proliferating cancer-cell artifact |
| **Branch 2: Glycosphingolipids / `UGCG` (4 genes)** | Moderate (`UGCG q = 8.2e-4`) | Null (`LoF p = 0.97`, subtracted ME/CFS GWAS `P = 0.34`) | Neuron-enriched, opposite (`-0.710 log2FC`, `UGCG -1.10`) | Muscle null (`p = 0.95`); blood `HexCer/Cer` ratio null (`P = 0.85`); `HexCer/LacCer` up, null in `N = 826` (`P = 0.16`) | Opposite sign in vivo |
| **Branch 3: Glycogen Metabolism (7 genes)** | Absent (tumor lines in 25 mM glucose) | Null (`LoF p = 0.43`, subtracted ME/CFS GWAS `P = 0.82`) | **Astrocyte-enriched (`+2.106 log2FC, P_perm = 0.0020`: `PYGM +5.56, PPP1R3C +5.37, PGM1 +1.49, GYS1 +0.79`)** | #1 muscle co-expression (`GYS1 rho = +0.758`), pan-brain (`rho = +0.159, p = 0.031`), astrocyte `PGM1 rho = +0.654`; Amsterdam `UDP-hexose` null (`p = 0.84`) | **Best in vivo astrocyte & muscle fit** |
| **Branch 4: Matriglycan / DGC / `HSPG2` (35 genes)** | — | Null (`LoF Z = +0.014, P = 0.68`; `MAGMA P = 0.62–0.90`; `0/35` coloc) | `UGP2` vs `FKTN` negative (`r = -0.136`); `FKTN` anti-correlates with `HSPG2` (`-0.457`) and `CLDN5` (`-0.590`) | NIH muscle matriglycan/DGC move **UP** (`P = 0.012 / 0.001`); plasma `DAG1` null (`p = 0.83`); `HSPG2` attenuates `-72%` (`p = 0.23`) after `CDH5+VWF+NRP1+LAMA2` | **Not supported across 0/5 modalities** |

- **Primary mtDNA myopathy contrast (`PXD083307`, *Genome Med* Dec 2026, `PMC13846075`):** Quadriceps biopsies (`8` primary mtDNA disease vs `10` HC, plus paired 4-wk NR `V5 vs V1`) show `UGP2` UP (`lfc = +0.654, g = +1.38 [+0.35, +2.42], q = 0.032`), slow-fiber `MYH7` UP (`g = +1.16`), and capillary endothelial UP (`g = +1.12, p = 0.024`); paired oral NR raises OXPHOS/TCA (`q = 0.03–0.05`) without shifting `UGP2` (`p = 0.77`). *Caveat:* baseline controls were acquired before NR trial runs (`med_log2 p = 8.7e-6`), requiring cross-batch caution on `V1 vs Controls` whereas paired `V5 vs V1` is interleaved.

---

## 4. `Borzoi` ISM, `Boltz-2` `UGP2` (`4R7P`) Allosteric Null, and Cultured-Cell Perturbations (`GSE252527`, `GSE178071`)

- **`Borzoi` 524-kb ISM (`UGP2` & `CSE1L`):**
  - `UGP2` Hap B `rs6742187 C>T` (`chr2:63,764,825`, `r² = 0.979` with `rs11677338`, `EH38E2003247` dELS): ME/CFS risk allele `C` preserves a canonical `TGACCT`/`AGGTCA` hormone-receptor motif (`RXRG p = 7.6e-6`, `RARG 3.1e-5`, `PPARA 6.5e-5`, `NR1H3/2`, `NR4A2`, `r_ISM = +0.57 to +0.76`) while lowering `UGP2` in 41 of 50 GTEx tissues (`Artery_Tibial p = 1.5e-18`, `Muscle_Skeletal -0.086, p = 1.3e-4`, `Brain_Caudate -0.065, p = 0.042`) and raising it in Whole Blood (`+0.034, p = 0.0045`).
  - `UGP2` Hap A promoter `rs6710763 G>T` (`r² = 0.850` with `rs6546029`, `EH38E2003299` PLS): disrupts ChIP-verified `TFAP2A/C` and `ZIC1::ZIC2` (`r_ISM = +0.46 to +0.59`).
  - `20q13.13 CSE1L` promoter `rs2252259 T>G` (TSS+40 bp, `r² = 0.787–0.949`): Borzoi predicts `logSED_Brain = -0.260`, `Muscle = -0.079` (`30×` stronger than `ARFGEF2` `-0.0088`).
  - `Pangolin`/`SpliceAI-10k` (`±5 kb`): confirms `Hap B rs11677338` is a direct-splicing null (`max UGP2 SAI = 0.0075`), nominating deep-intronic `rs13028805` (`SAI = 0.105`) for `GTEx Muscle CS2`.
- **`Boltz-2` `UGP2` (`PDB 4R7P`) structural null (computational, 3 seeds):** Reproduces crystal `4R7P` (`Cα RMSD = 0.89–1.34 Å`), places N-term `aa 1–11` `25.5 Å` from the active site (`508-aa` vs `497-aa` predicted catalytically equivalent: `UDP-Glucose P(bind) = 0.789 vs 0.784`, `UTP 0.716 vs 0.718`), and places **10 of 10 physiological metabolites** (`UDP-glucose`, `UTP`, `G1P`, `G6P`, `F1,6BP`, `PPi`, `ATP`, `AMP`, `NADH`, `citrate`) strictly inside the active cleft (`1.22–5.49 Å` from crystal `UDP-glucose`; **0 of 10** bridge the homodimer interface). *(For the companion 46-ligand `Boltz-2` `FKTN` 3D computational screen — predicted active-site binding for `citicoline`, `FAD`/`FMN` 3-seed C-loop stabilization, distal `uridine`, `dipyridamole` WT pose shift, and weak direct `D-ribitol` binding — see [`../striatal-eccentric-msn-genetics/DETAILS.md`](../striatal-eccentric-msn-genetics/DETAILS.md).)*
- **Immortalised human astrocyte lines (`GSE252527`), cortisol (`GSE178071`), and hand-assembled hormone-receptor screen (superseded on generality by Section 6 below):**
  - *Annotation-vs-expression discrepancy in `GSE252527` (re-derived independently from the count table):* In `GSE252527` (immortalised human astrocyte lines — an engineered `IDH1` wild-type / `R132H` pair — in culture, `1 µM ATRA` vs `DMSO` at 48 h, the only time point; three cultures per arm in two related lines labelled `IDH-WT` and `IDH-MUT` in the record), the samples annotated as retinoic-acid-treated show very low expression of classic response genes (`CYP26A1`, `RARB`, `DHRS3`, `TGM2`, `STRA6`; tens to hundreds of times lower in both lines; 9 of 11 pre-chosen RAR response genes run opposite while `CRABP2` runs the other way and `RARA` is flat) and the samples annotated as vehicle show high expression, so the treatment annotation and the expression data appear to be opposite. We therefore analysed the samples with the opposite labelling (this is our inference, not something the record states). Under that re-labelling (samples re-labelled by response genes, opposite to the record's annotation; `-0.44` under deposited labels), `UGP2` RNA was about 1.4-fold higher (`+0.454 [+0.110, +0.798], p = 0.023` in the line labelled `IDH-WT`; `+0.431 [+0.345, +0.517], p = 0.0019` in the line labelled `IDH-MUT`; pooled 6-vs-6 ignoring line `+0.443, p = 0.0076`; line-adjusted `+0.46 [+0.32, +0.59]`) — a change of a size shared by about a third (`30.6%`) of expressed genes (`58%` change at `p < 0.05`, rank 2,071st by `|t|`). `PPP1R3C` and `GYG1` were higher and `PYGB` lower, while `PGM1`, `GYS1`, and `GBE1` were unchanged, other `PPP1R3` subunits (`B/D/E/F/G`) fell, `AGL` is a debranching (breakdown) enzyme rather than anabolism, glycogen-synthesis genes as a set were not shifted relative to matched random sets (competitive `p = 0.09`; breakdown genes 5 up, 5 down), and `SLC2A1` showed no consistent change (`+0.039` vs `-0.57` across the two lines; no genotype-specific conclusion drawn). Among the 29 arms we assembled by hand (not a systematic search; p-values uncorrected), this was one of the few with higher `UGP2`, and `ATRA` also raises `DDIT4` (`+0.869`) and lowers `UGP2` in GBM cells (`GSE61002`). **Across 8 cohorts with usable annotation excluding `GSE252527` (Section 6.1), retinoic acid does not consistently raise `UGP2` (`-0.239, p = 0.16`) and lowers it in human striated cardiomyocytes via `RARA`.**
  - *Other hormone-receptor arms:* `PPARA` in primary human hepatocytes (`GSE17251` `WY-14643` 6h/24h `+0.362/+0.432, p = 0.014/0.0048`; all 6 engaged arms positive) raises `UGP2` but suppresses `PPP1R3C` (`-0.47 to -0.96`) and `GYS1` (`-0.39`) (fasting pattern). `RXR` (`bexarotene` GBM `-0.445`, `9-cis-RA` stellate `-0.565`, monocyte null), `LXR` (`GW3965` liver null, macrophages `-0.305`), `PPARD`/`PPARG` (null; `GSE8157` pioglitazone `-0.026, q = 0.83`), `NCOR1` siRNA (null), mouse `Nr2f1` cKO (null), and `NR2F2` shRNA (`-0.493`, opposite to derepression) fail to induce `UGP2`.
  - *Cortisol (`GSE178071`) & 50-arm screen:* Cortisol raises astrocytic `UGP2` (`+0.384 to +0.423, q <= 5.1e-5`) but suppresses `SLC2A1/GLUT1` (`-0.88 to -0.44`) and surges `DDIT4` (`q <= 4e-13`). Across 50 prior astrocyte/muscle compound arms, 0 of 50 tested non-glucocorticoids raised `UGP2` (`q < 0.05`) without a `GLUT1` drop or `DDIT4` surge in those public cell datasets. Standalone galactose salvage via `GALT/GALE` yields 0 net de novo UDP-glucose without `UGP2`.
  - *Preclinical `18-nt` ASO candidate windows (in-silico only):* Downstream intronic (`+7..+24`) `HNRNPH1/F` window `5'-CCCAACAGTCCCGGCAAA-3'` (`ΔSAI_don = +0.126, ΔPG_Brain = +0.101`, `0` 18-mer / `1` 16-mer hg38 off-targets) and exonic `5'-CTCAGTCCTCCCGCTTCC-3'`.

---

## 5. Independent `20q13.13 CSE1L` Myofiber, Cell-Free RNA (`GSE293840`), and Living Muscle (`GSE245661`) Audit

- **Genetics & Varshney myofiber coloc (Huang Dec 2026, `zenodo.24772218`):** `rs2252259-G` (bi-allelic in gnomAD, `A` AF = 0.0000; `META5_EHR Z = +5.60, P = 2.1e-8`; `NonUKB_META4 Z = +1.82, p = 0.069`; proxy `rs3091427` `NonUKB4 P = 0.043`) lowers `CSE1L` in 45/50 GTEx tissues (`Muscle_Skeletal NES = -0.333, p = 6.7e-59`; `Brain_Cortex -0.175, p = 1.2e-9`), colocalizing in Varshney single-nucleus skeletal muscle **Type IIa (`PP.H4 = 0.650`) and Type I (`0.561`) myofibers**, whereas `ARFGEF2` is null in muscle (`p = 0.50`, myofiber `H4 = 0.145 / 0.041`). `CSE1L` is highly constrained (`pLI = 1.000, LOEUF = 0.117`; rare `LoF+RareMis` null `p = 0.76`) with zero approved/clinical agonists in OpenTargets.
- **Plasma cell-free RNA (`GSE293840`, `93` ME vs `75` HC, 12-model `edgeR`/`limma-voom` sensitivity):**
  - Exact Huang model (`TMM + voomQW`, `~batch+site+sex+cond`): `log2FC = -0.218 [-0.311, -0.125], p = 7.66e-6, genome-wide BH = 0.0143`. Not site-confounded: strongest in balanced **Ithaca, NY alone (`51` vs `57`: `-0.312 [-0.434, -0.190], p = 1.70e-6, BH = 0.0051`)**, concordant in NYC (`-0.185, p = 0.074`).
  - **Normalization & cell-origin sensitivity:** Drops without compositional normalization (`raw library size`: `-0.068, p = 0.125`) because ME/CFS cfRNA shifts platelet/erythroid/monocyte fractions (`TMM norm.factors p = 0.0013`). Adjusting for all **5 circulating blood-cell-origin scores** attenuates `CSE1L` by 34% (`-0.218 -> -0.143, targeted p = 6.45e-4, genome-wide BH = 0.215`; Ithaca `-0.164, p = 0.00165`) alongside `XPO1` (`-0.098, p = 0.030`), whereas `ARFGEF2`, `STAU1`, and `DDX27` are null (`p >= 0.31`).
- **Living NIH muscle (`GSE245661`) vs blood/PBMC:** Four blood/PBMC cohorts (`NIH GSE251872`, `GSE227375` HiSeq women, `Cornell Vu 2023`, `GSE128078` 2-day CPET) are uniformly null for `CSE1L` (`p >= 0.22`), and SomaScan 5K/7K has no `CSE1L` aptamer. In living NIH ME/CFS muscle (`13` vs `12`), **`CSE1L` is higher (`+0.160 [+0.003, +0.318], p = 0.0467`) while flat across 6 bed-rest cohorts (`Z = +0.05`)**, moving alongside `KPNA3` (`+0.217, p = 0.0091`) and `KPNA4` (`+0.155, p = 0.024`). Across all 25 biopsies, `CSE1L` tracks the three-gene `KEAP1/CHAC1/NQO1` **`NRF2_Deficit_Score` (`r = +0.667, p = 2.7e-4; rho = +0.698, p = 1.0e-4`; case+age+sex-adjusted `beta = +0.890, p = 0.0012`; see [`../muscle-biopsy-vs-bedrest/`](../muscle-biopsy-vs-bedrest/) for shuffled-label limits on bed-rest residuals)**, `KPNA3` (`r = +0.679`), and `XPO1` (`r = +0.700`; within ME/CFS alone `n = 13`: `XPO1 r = +0.773, p = 0.0020`; `KPNB1 r = +0.641, p = 0.018`), while showing zero adjusted correlation with `ARFGEF2` (`p = 0.99`).

---

## 6. Calibrated Multi-Cohort Perturbation Crucible: Retinoids, ChIP-seq, `UGP2` KO, `CSE1L` KD, and FDA `NRF2` Activators

*(Independent perturbation follow-up testing generality, physical DNA binding, causal direction, and empirical negative-control calibration across public GEO, ChIP-Atlas, ENCODE, and Replogle Perturb-seq datasets. Not yet externally re-run.)*

### 6.1 `ATRA` and Selective RAR-Agonist Replication Across 9 Engaged Human Cohorts

No public human primary skeletal myoblast/myotube RNA-seq dataset (`n >= 3` per arm) treated with `ATRA` or selective RAR agonists exists in GEO as of December 2026; human striated iPSC-cardiomyocytes (`GSE176303`, `AM80` + `siRARA`/`siRARB`), four neural systems, an epithelial timecourse with `RARG` KO (`GSE295225`), and `SGBS`/`HepG2` (`GSE179347`) were tested alongside `DEAB` RA-inhibited organoids (`GSE232669`). One engineered heart-tissue study (`GSE245954`) was excluded after forensic QC revealed a 5–10× sequencing-depth drop, 4× lower `TNNT2` purity, 40× lower `COL3A1`, and 5× higher baseline `CYP26A1` in one treatment block. `DHRS3` rose in **8 of 8 cohorts with usable annotation** (`RARB` 6/6, `CYP26A1` up); **in `GSE252527`, direction was set by these response genes** (our inference, not stated in the record).

| Study & Arm (`n` treat / ctrl) | Cell System & Agent | Top RAR Positive Control (`log2FC`, p) | `UGP2` `log2FC` (95% CI) | `UGP2` p | `PPP1R3C` | `GYS1` | `PYGB` | `DDIT4` |
|---|---|---|---|---:|---:|---:|---:|---:|
| `GSE252527` (3 cultures/arm; re-labelled opposite to record) | Immortalised astrocyte line (`IDH-WT` label; `ATRA` 1 µM, 48 h only time point) | Direction set by 9/11 RAR genes (`CYP26A1` +5.49; `CRABP2` opposite) | +0.454 [+0.110, +0.798] *(re-labelled; -0.454 as deposited)* | 0.023 | +1.015 *(set p = 0.09)* | +0.006 | -0.472 | +0.869 |
| `GSE301755` (`3/3`) | Human H9 NSC (`TTNPB` pan-RAR vs NSC) | `RARB` +4.04 (5.9e-9) | **+0.410** [+0.316, +0.503] | 6.5e-5 | -0.339 | -0.471 | -0.182 | +0.313 |
| `GSE352749` (`3/3`) | Human iPSC-NSC (`ATRA` 50 nM) | `DHRS3` +5.32 (8.7e-8) | -0.069 [-0.211, +0.073] | 0.27 | +0.167 | -0.020 | -0.423 | +0.545 |
| `GSE304368` (`3/3` WT; `9/9` paired) | Human `SH-SY5Y` neuronal (`ATRA` 10 µM, 7 d) | `CYP26A1` +7.68 (3.8e-5) | +0.256 [-0.537, +1.050] (`9/9`: +0.197) | 0.45 (0.15) | -1.649 | -1.256 | -0.133 | -0.719 |
| `GSE263569` (`3/3`) | Human iPSC neural diff (`ATRA` 500 nM) | `STRA6` +1.82 (5.5e-7) | **-1.766** [-2.141, -1.392] | 8.3e-6 | NA | -0.012 | NA | -0.892 |
| `GSE176303` (`3/3` paired) | Human iPSC cardiomyocyte (`AM80` RARA/B) | `CYP26A1` +13.43 (3.7e-5) | **-0.965** [-1.731, -0.199] | 0.027 | -1.565 | -0.381 | -0.956 | +0.668 |
| `GSE176303` `siNC` → `siRARA` (`3/3`) | Striated cardiomyocyte genetic necessity | `CYP26A1` +9.51 → +4.90 | **-0.470** (0.048) → **-0.074** (0.65) | — | -0.491 → -0.142 | -0.188 → -0.151 | -0.712 → -0.345 | -0.137 → -0.205 |
| `GSE295225` WT `6 h` vs `48 h` (`3/3`) | Human `SCC-25` (`ATRA` 1 µM) | `CYP26A1` +7.48 (`6 h`), +6.07 (`48 h`) | **-0.042** (`6 h`, 0.44) → **+0.314** (`48 h`, 0.0025) | — | -0.864 → -0.930 | -0.142 → -0.637 | -0.064 → -0.820 | +0.062 → -0.698 |
| `GSE295225` `RARG KO` `48 h` (`3/3`) | Human `SCC-25` `RARG KO` (`ATRA` / `CD1530`) | `CYP26A1` +3.67 / `RARB` +0.67 | **+0.348** (0.0018) / **+0.471** (1.1e-4) | — | -0.207 / +0.275 | -0.550 / -0.619 | -0.746 / -0.637 | -0.104 / -0.062 |
| `GSE179347` (`3/6`) | Human `SGBS` adipocyte (`ATRA` 1 µM) | `CYP26A1` +2.37 (3.3e-7) | -0.150 [-0.453, +0.153] | 0.29 | -0.504 | -0.403 | -0.320 | +1.799 |
| `GSE179347` (`3/6`) | Human `HepG2` hepatocyte (`ATRA` 1 µM) | `CYP26A1` +5.58 (1.2e-11) | -0.084 [-0.252, +0.085] | 0.29 | -0.197 | +0.284 | -0.022 | +0.086 |
| `GSE232669` (`3/3`, orthogonal) | Day-60 cerebral organoid (`DEAB` RA inhib) | `CYP26A1` +0.29 (0.14, weak) | +0.065 [-0.198, +0.327] | 0.57 | -0.713 | +0.026 | -0.003 | -0.573 |

- **Random-effects pooling (with and without `GSE252527`):** Across the **8 cohorts with usable annotation excluding `GSE252527`**, `UGP2` = **`-0.239 [-0.570, +0.093], p = 0.16, I² = 97.2%`**; including re-labelled `GSE252527` (all 9 cohorts), `UGP2` = **`-0.158 [-0.463, +0.147], p = 0.31, I² = 96.9%`** (4 independent neural cohorts excl. `GSE252527`: `-0.299 [-0.941, +0.342], p = 0.36, I² = 98.5%`). Across cohorts, retinoic acid does not consistently raise `UGP2`, while glycogen breakdown (`PYGB` 8/8 down, `-0.424, p = 1.0e-4`), `PPP1R3C` (`-0.417, p = 0.035`, down 7/8 outside `GSE252527`), and `GYS1` (`-0.290, p = 0.0039`) decline overall. In striated cardiomyocytes (`GSE176303`), `AM80` suppresses the entire glycogen cassette (`UGP2` -0.965, `PPP1R3C` -1.565, `AGL` -1.088, `PYGB` -0.956, `PYGM` -0.702, `GYS1` -0.381, all p <= 0.027), fully rescued by `siRARA` (`-0.074, p = 0.65`) and only partially attenuated by `siRARB` (`-0.286, p = 0.030`).

### 6.2 Physical Nuclear-Receptor ChIP-seq (275 Datasets) and Chromatin Tracks at `2p15 UGP2`

Exact GRCh38 coordinates verified via Ensembl and UCSC `encodeCcreCombined`: `rs6742187` maps to `chr2:63,764,825` inside distal enhancer `EH38E2003247` (`63,764,659–63,765,007`); `rs11677338` maps to `63,721,535` inside `EH38E2003213`; `UGP2` spans `63,840,945–63,951,431` with promoter variants `rs6710763` (`63,841,654`) and `rs6546029` (`63,842,598`). Across **248 ChIP-Atlas hg38 (`q < 1e-5`) + 27 ENCODE IDR TF ChIP-seq experiments** (645 locus peaks) and **16 ENCODE neural/muscle chromatin tracks**:

| Factor | ChIP-Atlas Exps (Neural / Muscle / Liver) | Overlap `EH38E2003247` (`rs6742187`) | Within ±1 kb of `rs6742187` | Within ±2 kb of `rs11677338` | `UGP2` Promoter (`63.8405–63.8465 Mb`) | `UGP2` Introns (`63.8465–63.9514 Mb`) | Key Peak Locations |
|---|---:|---:|---:|---:|---:|---:|---|
| `RARA` | 89 (25 / 0 / 2) | **0** | 0 | 5 | **20** | **11** | Neural `RARA` at promoter `rs6546029`, strong intron-1 hotspot (`63.8464–63.8470 Mb`), 47 bp from `rs11677338`, 3.6 kb downstream of `rs6742187` |
| `RXRA` | 61 (1 / 0 / 7) | **0** | 0 | 3 | **27** | **27** | Neural `SK-N-SH` ENCODE peak overlaps `rs6710763`; liver/`HepG2` at `rs6546029` |
| `PPARA` | 11 (2 / 0 / 7) | **0** | 0 | 15 | **12** | **105** | Dense `HepG2` promoter & intronic occupancy |
| `NR2F1` | 11 (0 / 0 / 4) | **0** | **2** | 1 | **7** | **8** | hESC neural crest 332 bp & 818 bp upstream of `rs6742187`; promoter `rs6710763` |
| `NR2F2` | 27 (0 / 0 / 5) | **0** | **1** | 5 | **11** | **9** | Endometrial stromal 851 bp from `rs6742187`; liver/breast at promoter (`rs6546029`) |
| `RXRB` | 2 (0 / 0 / 2) | **0** | 0 | 1 | **9** | **7** | `HepG2` promoter (`rs6546029`) & introns |
| `NCOR1` / `NCOR2` | 25 / 14 (0 / 0 / 2) | **0 / 0** | 0 / 0 | 0 / 0 | **11 / 1** | **2 / 0** | `NCOR1` at promoter (`rs6546029`) & 3.1 kb downstream of `rs6742187` |
| `RARB` / `RARG` / `RXRG` | 6 / 2 / 0 (2 / 0 / 2) | **0 / 0 / 0** | 0 / 0 / 0 | 0 / 0 / 0 | **0 / 0 / 0** | **0 / 0 / 0** | Sparse or zero (`RXRG` = 0) public ChIP-seq coverage |

- **Chromatin state & coverage limit:** Both `EH38E2003247` and `EH38E2003213` are closed in 16/16 baseline ENCODE tracks (3 primary astrocyte, 4 motor neuron, 4 gastrocnemius muscle, 1 myoblast, 4 heart LV), whereas the `UGP2` promoter is open/active in 16/16. Zero public human skeletal-muscle or primary-astrocyte nuclear-receptor ChIP-seq datasets (and zero human `RXRG` ChIP-seq) exist, so inducible or cell-restricted binding at `EH38E2003247` stays unmeasured.

### 6.3 Direct `UGP2` Loss-of-Function Transcriptomes (`GSE137129` & Replogle `K562`)

Perenthaler et al. (*Acta Neuropathol* 2020, `GSE137129`, `n = 2/arm`, `H9` ESC & differentiated NSC `KO` and patient-mimicking `Met12Val` short-isoform `KI`) paired with Replogle 2022 `K562` `UGP2` CRISPRi (`n = 200` cells, 94.1% KD, calibrated vs 9,730 perturbations):

| Cohort & Genotype (`n`) | `UGP2` Effect | Glycogen Excl. `UGP2` (p) | ER/UPR 8-Gene Panel (p) | UDP-Sugar / N-Glyco 11-Gene (p) | `NRF2_10` Panel (p) | `CSE1L` `log2FC` / Z | NIH ME/CFS Muscle `rho` |
|---|---|---|---|---|---|---|---|
| `GSE137129` `H9 ESC` `KO` (`2/2`) | -2.10 (0.0022) | -0.031 (0.52) | +0.137 (0.067) | -0.066 (0.13) | +0.068 (0.11) | -0.064 (0.58) | +0.022 (null) |
| `GSE137129` `H9 ESC` `KI` (`2/2`) | -0.76 (3.5e-4) | -0.016 (0.91) | -0.185 (0.080) | +0.014 (0.78) | -0.057 (0.44) | -0.017 (0.85) | -0.004 (null) |
| `Replogle K562` CRISPRi (`200` cells) | Z = -0.84 (94.1% KD) | -0.439 incl. `UGP2` (`AGL` -0.04) | +0.035 (emp p = 0.47) | Flat (all `\|Z\| <= 0.15`) | -0.017 (emp p = 0.68) | Z = +0.085 | -0.043 (emp p = 0.18) |
| **`GSE137129` `NSC` `KO` (`2/2`)** | **-1.41** (auth FDR 0.0028) | **-0.757 (0.021)** | **+1.144 (0.0016)** | -0.187 (0.40; `GALE` -0.80) | +0.381 (0.11) | **+0.435** (auth +0.449, FDR 0.037) | +0.064 (null) |
| **`GSE137129` `NSC` `KI` (`2/2`)** | **-0.58** (0.010) | +0.215 (0.37; `GYS1` -0.56) | **-0.719 (4.0e-4)** | -0.162 (0.065) | **-0.603 (0.0012)** | -0.279 (0.26) | -0.049 (null) |

- In `NSC KO`, remaining glycogen enzymes drop (`GBE1` -1.44, `PGM1` -0.98, `AGL` -0.69, `PYGB` -0.36, `GYS1` -0.25), UPR markers surge (`DDIT3` +1.96, `HSPA5` +1.60, `HSP90B1` +1.54, `XBP1` +1.09, `HERPUD1` +1.09, `ATF4` +0.67), and `CSE1L` (+0.45, auth FDR = 0.037) plus `SLC7A11`/`FTH1`/`NQO1` rise. In `NSC KI` (which also shows 3.4× higher `PAX6`, indicating maturation-timing differences), `UPR` is not induced while `GYS1` (-0.563, p = 0.015) and `NRF2_10` (-0.603, p = 0.0012; `SLC7A11` -2.21, `PRDX1` -0.84, `TXNRD1` -0.61) fall.

### 6.4 6-Cohort `CSE1L` Knockdown Crucible & Bidirectional `CSE1L <-> NRF2` Loop

Tested across 6 independent human `CSE1L` KD/KO cohorts (`Replogle RPE1` vs 2,016 perts, `Replogle K562` vs 9,730 perts, `ENCODE ENCSR877CJJ` K562 CRISPR, `GSE290584` myeloid `TEX` shRNA early acute + Day-7 rebound, `GSE96852` `HEK293` siRNA, and `GSE24429` ovarian paired siRNA) alongside matched `KPNB1`, `XPO1`, `KEAP1`, and `NFE2L2` controls. Unweighted 10-gene `NRF2` averages look flat or elevated because heme/iron-stress genes (`Iron3`: `HMOX1`, `FTH1`, `FTL`) spike while core ARE redox enzymes (`Core4`: `NQO1`, `TXNRD1`, `SLC7A11`, `PRDX1`; `Core7`: +`SRXN1`, `GCLM`, `GCLC`) drop in 6 of 6 cohorts:

| Cohort & Perturbation | `CSE1L` KD | `Core4` ARE Redox (`n` down) | `Core7` Non-Iron `NRF2` (`n` down) | `Iron3` Heme/Ferritin (`n` up) | `KPNA4` | `KPNA3` | `NFE2L2` | `XPO1` | `KEAP1` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Replogle RPE1` `CSE1L` (`n = 276`, Z) | -4.21 | **-1.894** (`4/4`) | **-1.301** (`7/7`) | **+17.13** (`3/3`) | +4.01 | +4.42 | +4.10 | -2.97 | -0.02 |
| `Replogle RPE1` `KPNB1` ctrl (`n = 210`, Z) | -1.97 (`KPNB1` -5.13) | **-2.094** (`4/4`) | **-1.360** (`7/7`) | **+5.55** (`3/3`) | +3.58 | +2.03 | +2.27 | -2.63 | -0.18 |
| `Replogle K562` `CSE1L` (`n = 139`, Z) | -0.95 (82.6%) | **-0.436** (`4/4`) | **-0.285** (`4/6`) | **+1.17** (`2/2`) | +0.88 | +0.49 | +0.47 | -0.41 | +0.03 |
| `ENCODE K562` `CSE1L` CRISPR (`log2FC`) | -1.07 | **-0.197** (`4/4`) | **-0.070** (`5/7`) | +0.10 (`2/2`) | +0.38 | +0.51 | +0.22 | -0.10 | -0.12 |
| `GSE290584 TEX` `shCSE1L` Early (`log2FC`) | -2.49 | **-0.651** (`4/4`) | **-0.378** (`5/7`) | -0.09 (`1/2`) | +0.66 | +0.09 | +0.36 | -0.21 | -0.15 |
| `GSE96852 HEK293` `siCSE1L` (`log2FC`) | -1.67 | **-0.245** (`3/4`) | **-0.121** (`4/6`) | **+1.46** (`3/3`) | +1.41 | +0.92 | +0.09 | -0.37 | -0.39 |
| `GSE96852 HEK293` `siKPNB1` ctrl (`log2FC`) | -0.36 (`KPNB1` -0.72) | **-0.426** (`3/4`) | **-0.290** (`5/6`) | **+0.87** (`3/3`) | +1.00 | +0.70 | -0.05 | -0.37 | +0.10 |
| `GSE24429 Ovarian` `siCSE1L` (`log2FC`) | -2.87 | **-0.144** (`2/4`) | **-0.072** (`3/7`) | **+0.78** (`2/2`) | +0.98 | +0.12 | +0.43 | -0.22 | -0.30 |
| `GSE290584 TEX` `shCSE1L` Day-7 Rebound | -0.62 | +0.228 (`1/4`) | +0.346 (`1/7`) | +0.35 (`2/2`) | +0.87 | +0.63 | +0.35 | +0.26 | +0.06 |

- **4-cohort bulk meta & calibration:** `KPNA4` +0.845 [+0.475, +1.215] (p = 7.5e-6), `KPNA3` +0.406 (p = 0.030), `NFE2L2` +0.279 [+0.138, +0.420] (p = 1.1e-4), `XPO1` -0.196 (p = 1.6e-5, I² = 0%), `KEAP1` -0.228 (p = 6.0e-4), `SLC7A11` **-0.484 [-0.619, -0.348] (p = 2.4e-12, I² = 0%, 6/6 down)**, `TXNRD1` -0.320 (p = 0.030, 6/6 down), `PRDX6` -0.153 (p = 0.037), `NQO1` down 5/6 (-0.403 bulk, p = 0.19; `GSE24429` +0.31). Against 2,016 `RPE1` perturbations: `Core7` emp p = 0.027 (`L2`-matched p = 0.109), `Core4` emp p = 0.035 (`L2`-matched p = 0.139), `Iron3` emp p = 0.035 (`L2`-matched p = 0.050); `KPNB1` KD remains `Core7` `L2`-matched p = 0.035. `CSE1L` KD does **not** raise `KEAP1` (-0.228) or `CHAC1` (-0.310, p = 0.10), does not alter `UGP2` (-0.021, p = 0.59), and is null on the global NIH ME/CFS muscle core (`RPE1 rho = -0.030`, emp p = 0.78; `K562 rho = -0.040`, emp p = 0.22).
- **Reverse direction (`GSE262158` `siNFE2L2` in human vascular cells):** Direct `NFE2L2` knockdown lowers `NQO1` (-1.72 / -3.73), raises `CHAC1` (+0.294, p = 0.016 / +0.627, p = 0.0092), and **raises `CSE1L` (+0.375, p = 0.0036 in vascular smooth muscle; +0.276, p = 0.063 in endothelium)**, whereas strong `NRF2` activation (`NRF2-OE`, `DMF`, high-dose `SFN`) suppresses `CSE1L` (-0.81 to -1.03), documenting a bidirectional `CSE1L <-> NRF2` feedback loop.

### 6.5 FDA `NRF2` Activators (11 Cohorts + 15 Matched Negative-Control Drugs): `CHAC1` Dose Inversion & 0/8 Muscle-Core Null

Across 11 independent human cohorts covering `omaveloxolone` (`RTA-408`, incl. `GSE306153` with 1 failed `< 100k`-read replicate removed by automated QC), fumarates (`DMF`/`MMF`/`DRF`), `sulforaphane`, and `bardoxolone methyl` (`CDDO-Me`) plus genetic `KEAP1` KD (`RPE1`/`K562`) and `NRF2-OE` (`HUVEC`):

| Gene / Module (`k = 11` Primary Independent Arms) | Arms Up/Down | Random-Effects `log2FC` (95% CI) | Meta p | `I²` (%) | Interpretation |
|---|---:|---:|---:|---:|---|
| `HMOX1` / `NQO1` | `11/11 +` / `10/11 +` | **+3.534** / **+1.566** [+0.777, +2.354] | 5.8e-7 / 9.9e-5 | 99.8 / 99.6 | Strong canonical target engagement |
| `GCLM` / `TXNRD1` / `SRXN1` / `GCLC` | `9–11/11 +` | +1.418 / +1.187 / +0.944 / +0.409 | 1.4e-26 to 1.3e-4 | 69–99 | Broad redox-enzyme induction |
| `NFE2L2` / `SLC2A1` (`GLUT1`) | `9/11 +` / `7/11 +` | +0.270 / +0.260 | 0.0021 / 0.0072 | 91 / 89 | Mild autoregulation & `GLUT1` rise |
| **`KEAP1`** | `9/11 +` | **+0.216** [+0.078, +0.354] | **0.0021** | 89.7 | **Moves same (adverse) sign as ME/CFS muscle** |
| **`CHAC1`** | `6/11 +` | +0.649 [-0.391, +1.688] | 0.22 | 99.6 | **Sharp dose inversion:** down at low doses, spiked at high doses |
| **`UGP2`** / **`CSE1L`** / **`FKTN`** / **`PRDX6`** | `9/11 -` / `7/11 -` / `6/11 -` / `6/11 +` | -0.111 / -0.080 / -0.035 / +0.104 | 0.080 / 0.67 / 0.72 / 0.24 | 84–98 | **Not rescued overall** (`FKTN` rises only in `Oma` neurons +0.19 to +0.75) |
| `GYS1` / `PPP1R3C` / `PGM1` / `PYGB` | `GYS1` `8/11 -` | **-0.126** (0.033) / +0.140 / -0.051 / +0.055 | 0.033 to 0.77 | 81–98 | Glycogen synthesis slightly down or unchanged |
| `KDR` / `DLL4` / `PECAM1` / `CDH5` / `NOS3` | Mixed | +0.071 / -0.017 / -0.118 / +0.002 / -0.373 | 0.093 to 0.98 | 78–98 | Capillary endothelial markers not rescued |

- **Electrophile `CHAC1` dose inversion:** Sub-toxic doses lower `CHAC1` (`omaveloxolone` 120–125 nM in control neurons `-0.339, p = 0.016` and fibroblasts `-1.057, p = 0.030`; `sulforaphane` in `HUVEC` `-0.198/-0.235` and `MCF7` `-0.816/-1.196`; `MMF`/`DRF` 2.5 µM in astrocytes `-0.227/-0.188`; `GSE295444` `bardoxolone` in astrocytes `-0.407` and endothelium `-0.371`). Higher electrophilic doses spike `CHAC1` sharply (`omaveloxolone` 250–500 nM neurons `+0.448 to +1.343`, 370–1,110 nM fibroblasts `+2.389` and **`+4.547`** with `NQO1` collapse at 1,110 nM; `DMF` in `HRECs` `+2.660/+2.768`; 1 µM `bardoxolone` `GSE274283` astrocytes `+3.813` and neurons `+1.907`; `GSE295444` smooth muscle `+1.265`).
- **Empirical negative-control calibration (0 of 8 beat matched unrelated drugs on the living NIH ME/CFS bed-rest-residualized muscle vector `rho`, expected < 0; see [`../muscle-biopsy-vs-bedrest/`](../muscle-biopsy-vs-bedrest/) for shuffled-label limits):**

| Matched Panel (`n` neg controls) | `NRF2` Arm | `NRF2_10` Rank | ME/CFS Muscle Core `rho` | Rank on Muscle `rho` | Empirical p | Unrelated Drug Beating `NRF2` |
|---|---|---:|---:|---:|---:|---|
| `GSE295444` iPSC Astrocytes (`11` drugs) | `Bardoxolone` | **1 / 12** (+1.42) | +0.0805 (wrong sign) | 9 / 12 | **0.75** | `Vorinostat` (-0.074), `Taxol` (-0.071) |
| `GSE295444` iPSC Cardiomyocytes (`11` drugs) | `Bardoxolone` | **1 / 12** (+1.43) | +0.0322 (wrong sign) | 8 / 12 | **0.67** | `Vorinostat` (-0.127), `Taxol` (-0.092) |
| `GSE295444` iPSC Smooth Muscle (`4` drugs) | `Bardoxolone` | **1 / 5** (+2.09) | -0.0422 | 4 / 5 | **0.80** | `Rapamycin` (-0.079), `Vorinostat` (-0.076) |
| `GSE295444` iPSC Endothelial (`4` drugs) | `Bardoxolone` | **1 / 5** (+1.38) | +0.0117 (wrong sign) | 3 / 5 | **0.60** | `Rapamycin` (-0.070) |
| `GSE241672` `A549` (`4` chemicals) | `Sulforaphane` 10 µM | **1 / 5** (+0.12) | -0.0762 | 3 / 5 | **0.60** | `DNCB` (-0.178), `Diazinon` (-0.158) |
| `GSE241672` `MCF7` (`4` chemicals) | `Sulforaphane` 10 µM | **1 / 5** (+2.02) | -0.0017 | 3 / 5 | **0.60** | `Prochloraz` (-0.117), `DNCB` (-0.073) |
| `Replogle RPE1` (`2,016` perts) | `KEAP1` CRISPRi | **99.5th pct** | -0.0402 | 29.4th pct | **0.59** (`L2m` 0.62) | Generic background perturbations |
| `Replogle K562` (`9,730` perts) | `KEAP1` CRISPRi | **100.0th pct** | -0.0090 | 43.2nd pct | **0.86** (`L2m` 0.92) | Generic background perturbations |

---

## 7. Stage 22 Follow-Up: Living Human Exercise Time-Course, 24-Cohort Muscle Disease Specificity, Non-Electrophilic `KEAP1–NRF2` PPI Blockade, and 31-Arm Striated-Muscle `UGP2` Screen

*(Note: All Stage 21–22 multi-cohort perturbation, exercise, disease-specificity, `KEAP1` PPI, and striated-muscle screens in Sections 6–7 are our own public-data re-analyses and have **not yet been checked by an independent external auditor**. Strictly preclinical research biology; not clinical advice. Small primary-cell or rare-disease groups with fewer than five donors per arm are masked.)*

### 7.1 Living Human Vastus Lateralis Acute-Exercise Atlas (7 Paired Cohorts, 32 Arms)

Harmonized across 7 independent paired human vastus lateralis biopsy RNA-seq cohorts (`GSE252357`, `GSE318937`, `GSE107934`, `GSE120862`, `GSE151066`, `GSE202295`, `GSE302582`; aerobic/endurance `MICE`, sprint `SIE`, and resistance `RE`; canonical exercise controls `NR4A3`, `PPARGC1A`, and `HSPA1A` verified up in 7/7):

| Gene / Group | Immediate `0–0.5 h` (`k = 5`) | Early `1–4 h` (`k = 8`) | Mid `8 h` (`GSE252357` RE) | Late `24 h` (`k = 5`) | NIH ME/CFS Muscle (for contrast) |
|---|---|---|---|---|---|
| Controls `NR4A3` / `PPARGC1A` | `+3.64` / `+0.12` | `+6.21` (`3.3e-69`) / `+2.44` (`1.3e-118`) | `+2.36` / `-0.31` | `+0.27` / `-0.42` | — |
| **`CSE1L`** / **`KPNB1`** | `-0.012` / `-0.014` | `-0.010` (`0.65`) / `-0.005` (`0.78`) | `+0.127` / `+0.278` | **`+0.195` (`1.7e-8`, 5/5 +)** / **`+0.331` (`1.3e-21`, 5/5 +)** | `+0.167` (`0.021`) / `+0.08` |
| `XPO1` / `KPNA2` | `-0.074` / `+0.427` | **`+0.309` (`2.0e-12`)** / **`+1.057` (`2.1e-12`)** | `+0.015` / `+1.588` | `-0.091` / `+0.711` | — |
| **`KEAP1`** / `NFE2L2` | `-0.023` / `+0.401` | **`-0.089` (`2.0e-5`, 7/8 -)** / `+0.272` | `-0.254` / `+0.155` | **`-0.114` (`0.036`, 4/5 -)** / `+0.118` | **`+0.187` (`0.0069`)** *(opposite)* |
| **`NQO1`** / `GCLM` / `HMOX1` | `-0.127` / `+0.007` / `+0.690` | `+0.031` / `+0.148` / `+1.426` | `-0.058` / `+0.435` / `+0.335` | `+0.033` / **`+0.451` (`0.0044`)** / **`+1.446` (`1.5e-8`)** | **`-0.563` (`0.022`)** |
| **`CHAC1`** | `+0.743` (`0.0037`) | **`+1.203` (`2.7e-4`)** | `+2.432` | **`+0.146` (`0.50`, clears in MICE/SIE)** | **`+0.957` (`0.0018`)** |
| **`UGP2`** | `-0.039` (`0.066`) | `+0.050` (`0.017`) | `+0.176` (`0.051`) | `-0.032` (`0.65`) | **`-0.240` (`0.017`)** |

- `CSE1L` and `KPNB1` are strictly **24 h late-recovery** genes (silent at `0–4 h`, when `XPO1`/`KPNA2` peak). Normal recovery lowers `KEAP1` (`-0.089` to `-0.254`), activates `NFE2L2`/`GCLM`/`SRXN1`/`HMOX1`, and clears the early `CHAC1` surge by 24 h after endurance or sprint exercise (remaining elevated at 24 h only in eccentric resistance-damage muscle `GSE252357`).

### 7.2 24-Cohort Non-ME/CFS Human Muscle Pathology Atlas (9 Classes)

Benchmarking the 5-gene living NIH ME/CFS muscle pattern (`CSE1L` up, `UGP2` down, `KEAP1` up, `NQO1` down, `CHAC1` up) against Post-COVID (`Aschman 2023`) and **24 primary non-ME/CFS human muscle cohorts** spanning 9 pathology classes (bed rest `k = 6`, primary mitochondrial myopathy `k = 3`, heart failure `k = 1`, COPD `k = 2`, T2D `k = 2`, sarcopenia/aging `k = 3`, ICU sepsis `k = 3` arms, PAD ischemia `k = 3` arms, denervation `k = 2`):

| Pathology Class (`k` cohorts) | Match 5/5 | `CSE1L` Meta (p) | `UGP2` Meta (p) | `KEAP1` Meta (p) | **`NQO1` Meta (p)** | `CHAC1` Meta (p) |
|---|---:|---|---|---|---|---|
| **NIH ME/CFS (`GSE245661`)** | **1 / 1** | `+0.17` (`0.021`) | `-0.24` (`0.017`) | `+0.19` (`0.0069`) | **`-0.563` (`0.022`)** | `+0.96` (`0.0018`) |
| **Post-COVID (`Aschman 2023`)** | 0 / 1 | `+0.04` (`0.97`) | `-0.37` (`0.45`) | `-0.56` (`0.091`) | **`-0.932` (`0.036`)** | `+0.15` (`0.81`) |
| **All Non-ME/CFS Primary (`k = 24`)** | **0 / 24** | `+0.04` (`0.12`) | **`-0.16` (`0.0024`)** | `+0.04` (`0.29`) | **`+0.235 [+0.11, +0.36]` (`3.1e-4`; 20/24 +)** | **`+0.29` (`0.0029`)** |
| Bed Rest / Disuse (`k = 6`) | 0 / 6 | `+0.00` (`0.98`) | `-0.43` (`4.7e-10`) | `+0.23` (`5.3e-8`) | **`+0.27` (`0.015`, 5/6 +)** | `+0.79` (`0.050`) |
| Primary Mito Myopathy (`k = 3`) | 0 / 3 | `+0.24` (`0.23`) | `+0.27` (`0.12`) | `-0.02` (`0.83`) | `+0.27` (`0.16`, 3/3 +) | `+0.34` (`0.24`) |
| ICU Sepsis (`k = 3` arms; acute `GSE13205`) | 0 / 3 | `+0.18` (acute `+0.55`) | `-0.02` | `+0.10` (acute `+0.73`) | `+0.11` (3/3 +; acute **`+2.03`**) | `+0.39` (acute `+3.84`) |
| PAD Ischemia (`k = 3`) / T2D (`k = 2`) / COPD (`k = 2`) | 0 / 7 | `-0.21` / `+0.01` / `+0.15` | `-0.34` / `+0.03` / `+0.06` | `-0.16` / `-0.11` / `+0.00` | **`+0.48` (`1.5e-4`)** / **`+0.34` (`0.049`)** / `+0.22` | `+0.40` / `+0.12` / `-0.07` |

- **0 of 24** non-ME/CFS muscle cohorts reproduce all 5 genes. `UGP2` reduction, `KEAP1` rise, and `CHAC1` rise overlap bed rest and acute catabolic stress, whereas **inverted `NQO1` reduction** separates living ME/CFS (`-0.563`) and Post-COVID (`-0.932`) from **20 of 24** other muscle pathologies (`+0.235, p = 3.1e-4`).

### 7.3 Non-Electrophilic `KEAP1–NRF2` PPI Blockade vs Electrophiles (7 Fresh Cohorts incl. `KEAP1`-KO Proof)

Across 3 head-to-head same-cell studies (`GSE330151` primary hepatocytes `KI696` vs `CDDO-Me`, `GSE354488` `HYN` lung epi `KEAP1` KO / `NRF2-E79Q` vs `CDDO`, `GSE229914` `ARH-77` `KEAP1` KO ± `CDDO-2P-Im`) plus 4 independent human cohorts (`GSE221194` `KI696`, `GSE282652` pDC `KI696`, `GSE230608` `HepG2` `KEAP1` KO, `GSE287793` `HPPE`, `GSE271364` peptide-fumarate) compared with the 27 electrophile arms from Section 6.5:

- **Direct `KEAP1`-independent electrophilic stress proof (`GSE229914`):** Knocking out `KEAP1` raises `Core6 (+1.26)` and `NQO1 (+1.30)` while lowering `CHAC1 (-0.76)` and `DDIT3 (-0.86)`. Adding electrophilic `CDDO-2P-Im` (`0.1 -> 0.4 µM`) to those exact `KEAP1`-KO cells (lacking `KEAP1`) spikes **`CHAC1 (+1.13 -> +4.35)`** and **`DDIT3 (+0.71 -> +4.36)`** (`ISR4 +2.81`) while collapsing `NQO1 (-0.10)`, `CSE1L (-1.31)`, `UGP2 (-0.92)`, and `FKTN (-1.36)` — establishing that the severe electrophile ISR cliff is `KEAP1`-independent off-target toxicity.
- **Potency-matched selectivity (`7` non-electrophile/KO arms vs `13` high-dose electrophile arms at matched `Core6` `+1.26` vs `+1.74, p = 0.88`):** Non-electrophiles sharply reduce `DDIT3` (median `-0.01` vs `+1.57, p = 3.1e-4`), `ISR4` (`+0.18` vs `+1.50, p = 0.0064`), `ATF4` (`-0.04` vs `+0.41, p = 0.019`), and `ASNS` (`+0.31` vs `+1.30, p = 0.015`), improving `Core6 - CHAC1` selectivity (`+1.80` vs `+0.43, p = 0.029`; `Core6 - ISR4 +1.73` vs `+0.60, p = 0.0085`). Extreme or prolonged activation (`KI696` 48 h `CHAC1 +1.16`, `NRF2-E79Q +0.82`) still nudges `CHAC1` modestly, and pooling low-dose sub-toxic electrophiles narrows the class gap (`p = 0.19`).
- **Remaining limits for ME/CFS muscle:** Non-electrophilic/genetic `KEAP1` blockade modestly raises **`PRDX6` (`+0.31, p = 0.0070`; `+0.45 KI696`)** and **`FKTN` (`+0.21, p = 0.0016`)**, yet still fails to rescue `UGP2` (`-0.23` overall, `p = 0.15`; **`-0.59` under `KI696`**), raises `KEAP1` mRNA (`+0.64 KI696`) and `CSE1L` (`+0.36 KI696`), and does not reverse the global bed-rest-residualized NIH ME/CFS muscle profile (`mean rho = +0.03`, range `-0.09` to `+0.23`). No public human primary skeletal myotube `KI696` RNA-seq exists yet.

### 7.4 17-Cohort (`31`-Arm) Striated-Muscle & Myotube `UGP2`/Glycogen Screen

Screening 31 human striated-muscle, myotube, cardiomyocyte, and living vastus lateralis perturbation arms across 17 independent cohorts (all canonical positive controls verified; **0 of 31 clean wins** raising both `UGP2` and glycogen synthesis without atrophy or stress trade-offs):

| Pathway & Representative Cohort | Positive Control | `UGP2` log2FC (p) | `GlycoAnab5` / `PPP1R3C` / `GYS1` | `Atrophy2` / `DDIT4` / `CHAC1` | Trade-Off Summary |
|---|---|---|---|---|---|
| Glucocorticoid (`GSE112101` Methylpred 6 h; `GSE220158` Oral Pred RCT `11/11`) | `FKBP5` +4.10 / `GLUL` +0.55 | **`+1.64` (`2.6e-5`) / `+0.61` (`0.0069`)** | `+0.25` / `+0.38` (`PPP1R3C -0.64 / +0.25`) | Atrophy **`+1.31 / +0.32`**; `DDIT4 +0.89`; `CHAC1 +0.76` (in vivo) | Only strong `UGP2` inducers; trigger atrophy/stress |
| `AMPK` (`GSE282850` `AICAR` 2 mM, myotubes) | `PDK4` +0.41; `PGM1` +0.83 | **`+0.30` (`0.037`)** (`GBE1 +0.85, FKTN +0.55`) | `-0.04` / **`-1.53`** / **`-0.62`** | Atrophy `-0.51`; `DDIT4 -3.34`; `CHAC1 -2.69` | Clean on stress/atrophy, but represses `PPP1R3C`/`GYS1` |
| `ERRa/g` dKO (`GSE165963`, `hiPSC-CM`) | `ESRRA` -3.14; `PDK4` -1.23 | **`-1.26` (`5.8e-4`)** | **`-1.42`** / `-1.42` / `-1.51` | `-0.50` / `-0.44` / `-1.69` | Endogenous `ESRRA/ESRRG` required for basal `UGP2` + glycogen |
| `ESRRG` OE (`GSE165966`, `hiPSC-CM`) | `ESRRG` +7.38; `PDK4` +1.03 | **`-0.69` (`4.7e-4`)** | `-0.01` / `+0.32` / **`+0.75`** | `-0.88` / `-1.37` / `-1.49` | Splits `GYS1`/`PPP1R3C` up vs `UGP2` down |
| Insulin Clamp 3 h (`GSE22309`, `20/20`) / `EPS` 24 h (`GSE200335`, `7/7`) | `DDIT4` -0.44 / `IL6` +3.42 | `+0.15` (`0.14`) / `+0.17` (`0.055`) | `+0.30` (**`PPP1R3C +0.94`**) / `+0.08` | `-0.44` / `-0.05` | Insulin boosts `PPP1R3C` with modest NS `UGP2` |
| Metformin RCT (`GSE157585`), `PPARD` (`GW501516`), `PPARG` (Pioglitazone), `NR`/Niacin, Chronic Training | Verified per arm | `-0.03` to `+0.17` (all NS) | Flat / null (note Pioglitazone `FKTN +0.63`) | Mostly flat | Null on `UGP2`; `MAF` OE lowers `UGP2` (`-0.40` to `-0.56`); hypoxia crashes `FKTN` (`-1.25`) |

---

## 8. Stage 23 Adversarial Crucible: Human `NQO1*2`/`NQO1*3` Knockout Genetics, 22-Gene Redox/Transport Causality, Myofiber & Cell-Composition Adjustment, and Public Muscle Cohort Census

*(Note: This Stage 23 adversarial follow-up is our own public-data analysis and has **not yet been checked by an independent external auditor**. Research hypotheses only; not clinical advice.)*

### 8.1 Human Natural Knockouts (`NQO1*2` & `NQO1*3`) and 22-Gene Redox/Transport Causal Genetics

- **`NQO1*2` (`rs1800566` `p.Pro187Ser`), `NQO1*3` (`rs1131341` `p.Arg139Trp`), `rs141039288`, and `768k` rare burden are tightly null:** Positive controls verify that `NQO1*2` proxy `rs12232410` (`r² = 0.988`) lowers `deCODE` 35k plasma NQO1 by **`-0.87 SD` (`F = 7,639`)**, independent non-PAV regulatory cis-pQTL `rs141039288` lowers plasma NQO1 by **`-0.88 SD` (`F = 1,760`)**, and `NQO1*3` (`rs1131341`) is the exact GTEx v10 skeletal muscle exon-4-skipping sQTL (`PIP = 1.000`). Across all 12 ME/CFS and fibromyalgia GWAS outcomes and `768k` UKB 500k + AoU 284k WGS rare-variant burden tests (min non-syn `p = 0.271`), genetic `NQO1` loss shows zero risk increase:
  - `NQO1*2` (`rs1800566`): `NonUKB_META4 OR = 0.998 [0.973, 1.025], p = 0.892, MDE80 = 1.038`; `Pure_ME_RESID OR = 1.002 [0.994, 1.011], MDE80 = 1.012`; `CFS2_META OR = 1.002 [0.974, 1.031]`; `DecodeME_All 1.008`; `FM_Meta 0.997` (cis-pQTL MR per -1 SD NQO1: `NonUKB_META4 OR = 0.998, MDE80 = 1.044`).
  - `NQO1*3` (`rs1131341`): `CFS2_META OR = 0.982 [0.930, 1.036], p = 0.504`; `Pure_ME_RESID 1.000, p = 0.990`. Non-PAV `rs141039288`: `NonUKB_META4 OR = 1.002 [0.939, 1.070], p = 0.942`.
  - **Conclusion:** Living-muscle `NQO1 ↓` is a downstream readout rather than primary genetic `NQO1` deficiency.
- **22-gene redox (`13`) + nuclear-transport (`9`) genetic screen:** Integrating `MAGMA v1.10`, `GTEx v10` SuSiE eQTL/sQTL coloc, `SingleBrain` 7-cell-type SMR, `UKB-PPP` 54k / `deCODE` 35k cis-pQTL MR, and `768k` rare burden (`388` tests, min `q = 0.673`), **only `CSE1L` and `PRDX6` show ME/CFS genetic support**:
  - **`CSE1L` (`20q13.13`):** `MAGMA CFS2 Z = +5.98 (p = 1.1e-9)`, `Pure_ME Z = +3.20 (7.0e-4)`, GTEx `H4 = 0.815` BA9 / `0.732` muscle, `SingleBrain Ast p = 3.0e-4` (lower = risk).
  - **`PRDX6` (`1q25.1`):** `MAGMA CFS2 Z = +4.01 (3.0e-5)`, `Pure_ME Z = +3.22 (6.3e-4)`, GTEx brain sQTL **`H4 = 0.784` (`Pure_ME 0.753`, `FM 0.001`)**, `UKB-PPP` clean non-PAV cis-pQTL MR **`NonUKB_META4 OR = 0.757 [0.645, 0.887], p = 6.1e-4`**.
  - **`KPNA2` (`17q24.2`) is fibromyalgia-driven:** `FM_Meta Z = +4.67 (p = 1.5e-6, GTEx Caudate H4_FM = 0.759)`, vanishing in residualized ME/CFS (`Pure_ME Z = -2.29, H4 = 0.004`). Removing `CSE1L` and `PRDX6` collapses all `MAGMA` pathway sets to null (`Union_22` ex-`CSE1L`/`PRDX6` `CFS2 p = 0.222`, `Pure_ME p = 0.235`).

### 8.2 Adversarial Myofiber-Type & Cell-Composition Adjustment (`M0 -> M4_FULL`) and Open Cohort Census

Across 4 human muscle atlases (`Tabula Sapiens`, `HPA`, `SKM 27-ct`, `GSE130977` 9 paired donors), **`NQO1` is 5–11× endothelial-enriched** over myonuclei (`Tabula Sapiens` `101.3 vs 18.3–19.2 CPM`; `HPA` `72.9 vs 6.6`; `SKM` `0.298 vs 0.038–0.114`) and slightly higher in Type IIa than Type I fibers (`GSE130977` `-0.587, p = 0.017`), whereas `UGP2`, `KEAP1`, `CHAC1`, and `PRDX6` are myofiber-enriched (`UGP2` and `PRDX6` higher in slow fibers). Fitting progressive `limma` eBayes + exact OLS composition models (`M0_AgeSex` through `M4_FULL`: Age + Sex + `SlowVsFast` + Endothelial + Immune + FAP + Satellite; group `VIF = 1.25`) in NIH `GSE245661` (`Clean N = 24` & `Full N = 25`):

| Gene (NIH Clean `N = 24`) | `M0_AgeSex` | `M1` (+FiberType) | `M2` (+Endothelial) | **`M4_FULL`** (`p_eBayes` / `p_OLS`) | `%` Atten (`M4`) | Full `N = 25` `M4_FULL` | Verdict |
|---|---|---|---|---|---:|---|---|
| **`NQO1`** | `-0.574` (`0.021`) | `-0.581` (`0.028`) | `-0.636` (`0.016`) | **`-0.542` (`0.048` / `0.070`)** | **+6%** | **`-0.613` (`0.028`)** | **Survives intact** (replicates on GEO logCPM, +6% atten) |
| **`CHAC1`** | `+0.977` (`0.0012`) | `+0.851` (`0.0044`) | `+0.837` (`0.0050`) | **`+0.802` (`0.0093` / `0.017`)** | **+18%** | **`+0.804` (`0.0065`)** | **Survives cleanly** |
| **`KEAP1`** | `+0.183` (`0.0072`) | `+0.150` (`0.024`) | `+0.127` (`0.028`) | `+0.124` (`0.054` / **`0.024`**) | +32% | `+0.113` (`0.069`) | Partial endothelial/fiber confounding (~1/3; partial `r = -0.69` EC) |
| **`CSE1L`** | `+0.162` (`0.020`) | `+0.135` (`0.053`) | `+0.172` (`0.020`) | `+0.134` (`0.065` / **`0.043`**) | +17% | **`+0.148` (`0.040`)** | Mostly intact (~83%), borderline power |
| **`UGP2`** | `-0.239` (`0.020`) | `-0.188` (`0.062`) | `-0.235` (`0.033`) | `-0.217` (`0.058` / `0.065`) | +9% (`M1` 22%) | `-0.213` (`0.051`) | Partial slow-fiber mediation (~10–22%) |
| **`PRDX6`** | `+0.087` (`0.234`) | **`+0.140` (`0.047`)** | `+0.085` (`0.279`) | **`+0.159` (`0.014` / `0.0039`)** | **-83%** *(unmasked)* | **`+0.133` (`0.048`)** | **Unmasked intrinsic upregulation** once slow-fiber loss is adjusted |

- **External cohorts & public repository census:** In Post-COVID `Aschman 2023`, `SlowVsFast` (`+0.080`) and `Endothelial` (`+0.125`) are slightly positive while `NQO1` drops `-0.932` (`-1.106` excl. outlier `PCS4`), arguing against a capillary-loss artifact. Across **22 strict `n >= 5` non-ME/CFS human muscle pathology cohorts**, compensatory `NQO1` induction also survives fiber-type and endothelial adjustment (`M0 +0.243 [p = 2.1e-4] -> M1 +0.224 [p = 5.5e-4, 17/22 +] -> M2 +0.197 [p = 0.0016, 16/22 +]`; `6/6` paired bed rest `+0.272 -> M1 +0.316 [p = 0.011]`). Programmatic census across GEO, BioProject, ENA, PRIDE, MassIVE, ArrayExpress, and EuropePMC through Dec 22, 2026 confirms **0 additional open human ME/CFS, Long COVID, or fibromyalgia skeletal muscle RNA-seq, snRNA-seq, or proteomics matrices** exist publicly beyond `GSE245661` and `Aschman 2023` DE summaries (`Tryfonos 2025` Karolinska `PMC12485287`, `Aschman 2023` raw counts/proteome, and `Nguyen/Walder 2026` Deakin iPSC myotubes are request-gated).

---

## 9. Directory Layout, Optional Raw `.sra` Scanner, and Public Sources

Note: The tables in `data/` are derived summaries computed strictly from open-access NCBI SRA RNA-seq runs (not controlled-access data).

```text
ugp2-nt5c2-muscle-splicing/
├── README.md
├── DETAILS.md
├── reproduce.py                                     # End-to-end verification script (~5 s)
├── src/sra_junction_scan_v2.cpp                     # Optional C++17 libncbi-vdb direct .sra scanner
├── probes/probes_ugp2_nt5c2_wasf3_xbp1.tsv          # 212 GRCh38/GENCODE-v47 24-bp/36-bp probes
└── data/                                            # 7 derived summary TSVs from public SRA/GWAS
```

Optional live `.sra` scanning (`g++` + `libncbi-vdb.so.3`):
```bash
g++ -O3 -std=c++17 src/sra_junction_scan_v2.cpp -o src/sra_junction_scan_v2 -l:libncbi-vdb.so.3
python reproduce.py --scan-sra /path/to/local_file.sra
```

- **Public sources:** `GSE245661` / `PRJNA954397` (Walitt et al., *Nat Commun* 2024); isolated myofiber & cell-type atlases (`GSE130977`, Tabula Sapiens, HPA, SKM 27-ct); external muscle/exercise/pathology/cell GEO cohorts `GSE186045`, `GSE252357`, `GSE302582`, `GSE318937`, `GSE107934`, `GSE120862`, `GSE151066`, `GSE202295`, `GSE144304`, `GSE111016`, `GSE262824`, `GSE231509`, `GSE100281`, `GSE27536`, `GSE78929`, `GSE13205`, `GSE120642`, `GSE287118`, `GSE252128`, `GSE314430`, `GSE143979`, `GSE129811`, `GSE42986`, `GSE1462`, `GSE224900`, `GSE282850`, `GSE160987`, `GSE133261`, `GSE253253`, `GSE260786`, `GSE102138`, `GSE157712`, `GSE220158`, `GSE273041`, `GSE112101`, `GSE243339`, `GSE157585`, `GSE229658`, `GSE200335`, `GSE199225`, `GSE137832`, `GSE22309`, `GSE28206`, `GSE197727`, `GSE283853`, `GSE165963`, `GSE165966`; `KEAP1` PPI/KO, astrocyte, RAR, `UGP2` KO, `CSE1L` KD, and `NRF2`-activator cohorts `GSE330151`, `GSE354488`, `GSE229914`, `GSE221194`, `GSE282652`, `GSE230608`, `GSE287793`, `GSE271364`, `GSE252527`, `GSE301755`, `GSE352749`, `GSE304368`, `GSE263569`, `GSE176303`, `GSE295225`, `GSE179347`, `GSE232669`, `GSE137129` (Perenthaler 2020), `GSE290584`, `GSE96852`, `GSE24429`, `GSE262158`, `GSE306153`, `GSE313552`, `GSE274283`, `GSE241672`, `GSE295444`, `GSE295447`, `ENCSR877CJJ`, `GSE178071`, `GSE17251`, `GSE53399`, `GSE224279`, `GSE124053`, `GSE121023`, `GSE61002`, `GSE292959`, `GSE66988`, `GSE158022`, `GSE40789`, `GSE8157`, `GSE308413`, `GSE233131`, `GSE237653`; Replogle 2022 (`RPE1`/`K562` Perturb-seq); ChIP-Atlas hg38 & ENCODE GRCh38; cfRNA `GSE293840`; blood/PBMC `GSE251872`, `GSE227375`, `GSE214283`, `GSE128078`; proteomics `PXD083307`; Huang (`zenodo.24772218`); DecodeME; US MVP; FinnGen R12/R13; GTEx v10/v11; eQTL Catalogue; SingleBrain (`zenodo.14908182`).
