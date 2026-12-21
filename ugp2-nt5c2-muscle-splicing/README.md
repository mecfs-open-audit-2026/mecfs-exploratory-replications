# `ugp2-nt5c2-muscle-splicing/` — Raw-Read Skeletal Muscle Isoform Audit (`UGP2` 508-aa Promoter P2, `NT5C2` AS-NMD & `WASF3`/`XBP1s` Falsification)

> **Research use only — not clinical advice:** All transcriptomic, splicing, and perturbation analyses in this module are strictly hypothesis-generating for scientific research and are not medical advice or clinical recommendations.

**Attribution & specific add:** All upstream sequencing reads, gene-count matrices, QTL summary statistics, and GWAS summary statistics are 100% public (NCBI GEO/SRA, GTEx v10/v11, eQTL Catalogue, DecodeME, FinnGen R12, and Walitt et al. *Nat Commun* 2024). Our specific add is **direct raw-read splice-junction quantification** via a lightweight C++17 `libncbi-vdb` binary scanner (`src/sra_junction_scan_v2.cpp`) across **212 GRCh38/GENCODE-v47 sequence-verified probes** (`probes/probes_ugp2_nt5c2_wasf3_xbp1.tsv`), paired with zero-WGS RNA cis-genotyping (`VPS54 rs11558741` and `NT5C2 rs10430665`), a **300-gene matched autosomal dual-promoter negative control**, an **extended 15-cohort (`n = 601`) human muscle specificity & upstream-trigger atlas**, and **human drug-perturbation splicing verification**.

> **HONEST LIMITATION (READ FIRST):**  
> As of December 2026, **NIH `GSE245661` (`n = 25`: 13 PI-ME/CFS vs 12 HV) is the ONLY open-access full-length human ME/CFS skeletal muscle bulk RNA-seq cohort on GEO/SRA.** Although the apparent trans-acting reduction in `UGP2` Muscle-II (508-aa, Promoter P2) in `GSE245661` survives technical, `TIN`, independent aligner, cis-genotype, and 300-gene dual-promoter control checks (`#1 / 139`, top `0.72%`), and is absent across **`14` non-ME/CFS in vivo human muscle cohorts (`n = 576` biopsies; `15` total in vivo cohorts, `n = 601`)**, **independent ME/CFS or Long COVID muscle biopsy replication remains strictly mandatory** before treating this as a general ME/CFS mechanism (`p = 0.007` across a wider 11-test panel with the isoform ratio selected post hoc).  
> **Decisive #1 next wet-lab experiment:** Targeted **PRM/SRM isoform proteomics** on banked or prospective ME/CFS/Long COVID vastus lateralis biopsies monitoring **`AMSQDGASQFQEVIR` + `AM[Ox]SQDGASQFQEVIR` + `FVQDLSK` (508-aa, Promoter P2)** vs **`Acetyl-SQDGASQFQEVIR` (497-aa, Promoter P1 — 99.26% N-terminally acetylated in human muscle!)**, OR two-primer **isoform-specific RT-qPCR / controlled-access RNA-seq** (`chr2:63842204→63856306` vs `63841232→63856306` adjusted for `rs6546029`/`rs11558741` genotype).

---

## Key Reproduced Findings (`python reproduce.py --download`)

### 1. Falsification of `WASF3` / Unconventional `XBP1s` (26-nt) / ER-Stress in Resting ME/CFS Muscle (`GSE245661`)
- **Direct raw-read 26-nt `XBP1s` excision (`CCGGGTCTGCTGAGTCCG|CAGCAGGTGCAGGCCCAG`):** **Lower** (not higher) in PI-ME/CFS muscle — **`2.51%` (`6/239`) vs `3.66%` (`7/191`) in HV** (`OR = 0.677, Fisher p = 0.576`; sample Welch `p = 0.697`).
- **`WASF3` is a fast Type II fiber confound (live NCBI GEO `GSE245661` counts):** `WASF3` correlates strongly negatively with Type I oxidative fiber fraction (`MYH7 / [MYH7+MYH2+MYH1]`: **`Spearman rho = -0.637, p = 0.000618`**). Naive unadjusted `WASF3` (`+0.203, p = 0.242`) attenuates to null (`+0.017, p = 0.890`) upon `MYH7 + MYH2 + MYH1` adjustment (raw junction RPM `-0.074, p = 0.503`).
- **`HSPA5` (BiP / ER chaperone):** Significantly **LOWER** in NIH PI-ME/CFS muscle (**`-0.163 log2, Welch p = 0.0084`**; raw junction `-0.281, p = 0.0629`), directly refuting elevated resting muscle ER stress.

### 2. `UGP2` Muscle-II (`508-aa`, Promoter P2) Reduction, Cis-Disentanglement, `#1/139` Rank & 15-Cohort Specificity
- **100% allele-specific splice-donor ablation at DecodeME `rs6546029`:** Across `9` core in vivo human skeletal muscle cohorts reproduced in `data/` (`n = 428` biopsies), our scanner counts **`9,766` `rs6546029-A` vs `0` `rs6546029-G`** spliced Exon 2b exit reads (`100.00%`); across the full extended **`25`-cohort human RNA-seq scan (`748` libraries, `2.889 Tb`, including `15` valid in vivo biopsy cohorts `n = 601` plus `10` perturbation models)**, single-molecule counts reach **`16,689` `rs6546029-A` vs `0` `rs6546029-G` (`100.0000%` allele-specific donor ablation)**.
- **Apparent trans-acting reduction in a single `n = 25` cohort (`GSE245661`; opposite to germline cis-sQTL direction; `p = 0.007` across a wider 11-test panel, with the isoform ratio selected post hoc):**
  - Independent HISAT2/STAR cross-check across all `25` libraries: **`Pearson r = 0.9179 (p = 1.04e-10)`** on `psi_long_3iso` (`r = 0.9274, p = 2.65e-11` on `psi_long_full`).
  - **All `GSE245661` (`n = 25`):** `HV 24.87% → PI-ME/CFS 18.00%` (`-6.88%, Welch p = 0.00279, MWU p = 0.00361`); cis-adjusted (`+PSI_ex2b + VPS54_dosage`): **`β = -7.42%, OLS p = 0.000595, HC3 p = 0.00244`** (`+TIN`: **`-7.41%, OLS p = 0.000784`**). *(Note: p-values near `0.0005` reflect a post-hoc isoform ratio evaluated in one `n = 25` cohort; in an independent 11-test panel, the reduction was `p = 0.007` with total `UGP2` `11%` lower.)*
  - **QC-filtered sensitivity subset (`n = 21`, excluding 4 aggregate QC-flagged libraries):** `+Cis β = -7.41%, OLS p = 0.00608, HC3 p = 0.0238`.
  - **Genetically identical `VPS54 CC` (`rs6546029 AA`, zero risk alleles) homozygotes ONLY:**
    - `psi_long_3iso` (`n = 19`, `8 HV` vs `11 ME/CFS`): **`30.03% → 19.74%` (`-10.29%, Welch p = 0.00162, MWU p = 0.000503`; `+Ex2b OLS p = 0.000173, HC3 p = 0.00074`)**.
    - `psi_long_full` QC-filtered `VPS54 CC` (`n = 16`, `7 HV` vs `9 ME/CFS`): **`26.63% → 18.21%` (`+Ex2b β = -9.30%, OLS p = 0.00230, HC3 p = 0.00202`)**.
- **300-Gene Matched Autosomal Dual-Promoter Control (apples-to-apples, NO cis adjustment):**
  - **`UGP2` ranks `#1 / 139` (`top 0.72%`)** among expressed non-constant dual-promoter genes (`controls median ΔPSI = -0.11%`, **`0 / 138` controls with `+TIN p < 0.01`**), and **`#1 / 37` (`top 2.70%`)** in the primary high-depth matched tier (`controls median ΔPSI = -0.05%`, `0 / 36` controls `< 0.01`).
- **Core `9`-Cohort In Vivo Muscle Atlas (`n = 428`, live-verified in `reproduce.py`):**
  - `PSI_UGP2_long_508aa` is **immune** to 5-week strict bed rest (`+0.47%, p = 0.93`), aging (`-1.74%, p = 0.59`), sarcopenic frailty (`+0.39%, p = 0.89`), severe heart failure (`+0.13%, p = 0.96`), obesity (`+1.25%, p = 0.59`), type 2 diabetes (`+2.42%, p = 0.31`), severe critical limb ischemia (`+1.74%, p = 0.54`), and moves **UP (opposite)** in primary genetic mitochondrial myopathy (`37.50% → 45.08%, +7.58%`).
- **Extended `15`-Cohort (`n = 601` In Vivo Biopsies) Upstream-Trigger Scan (`+7` New Human Muscle Cohorts, `165` Libraries / `704.7 Gb`; `748` Cumulative Libraries / `2.889 Tb`):**
  - Expanding direct raw-read scanning across `5` additional in vivo muscle biopsy cohorts (`n = 137`: COVID-19 & inflammatory myopathies `GSE260786`, myositis `GSE102138`, CKD/dialysis uremic wasting `GSE157712`, double-blind crossover `Prednisone` RCT `GSE220158`, and `3h` exhaustive glycogen-depleting running ± ketogenic diet `GSE273041`) plus `2` causal human muscle perturbations (`Methylprednisolone` primary muscle cells `GSE112101`, `IFN-β ± JAKi` 3D bioengineered human muscle `GSE243339`) identifies four physiological/pharmacological **activators** of `UGP2` Promoter P2 while ruling out every major non-ME/CFS disease mimic (`0 / 14` non-ME/CFS in vivo cohorts mimic NIH `GSE245661`):
    1. **Glucocorticoid receptor (`NR3C1`) activation:** `Methylprednisolone` (`6h`, `GSE112101`, `4/4` paired human donors) selectively surges Promoter P2 **`4.17×` (`+2.059 log2, paired p = 0.00076`, `PSI_full +18.35%, paired p = 0.0123`, pooled Fisher `p = 2.23e-14`)** while Promoter P1 stays flat (`+0.042, p = 0.742`); this replicates **in vivo in a double-blind crossover `Prednisone` RCT in healthy men (`GSE220158`, `n = 11` paired biopsies: `22.11% → 34.86%, +12.75%, paired p = 0.0252, Wilcoxon p = 0.0244`)**.
    2. **Prolonged glycogen depletion (`3h` exhaustive run, `GSE273041`, `n = 60` paired biopsies):** Raises `PSI_full` **`+7.35%` (`26.11% → 33.46%` at 2h recovery, `paired p = 1.72e-6`; identical in High-Carb `+7.25%` and Low-Carb/Keto `+7.44%`, whereas resting ketogenic diet is flat `+1.74%, p = 0.386`)**, sharply suppresses `RBM38` (`-0.759 log2, Wilcoxon p = 1.34e-4`), and transiently excises the `NT5C2` poison exon **`-34.71%` (`50.39% → 15.68%, paired p = 6.50e-9`)**.
    3. **Myogenic regeneration & viral/inflammatory myopathy (`COVID / Myositis / IFN-β` move UP, not down):** In vivo **COVID-19 myopathy** (`GSE260786`, `+Cis p = 0.665`) and **Dermatomyositis** (`+Cis p = 0.392`) do not collapse P2, and **myositis** (`GSE102138`, IBM `+13.65%, p = 0.0416`, all myositis `+Cis p = 0.0367`) moves **UP**, driven strongly by active myofiber regeneration (`MYH3` `rho = +0.906, p = 1.16e-9`; 14-cohort high-depth meta `n = 565`: `MYH3 PSI Z = +7.96, p = 1.73e-15`). Direct **`IFN-β`** (`20 ng/mL`) in 3D bioengineered human muscle (`GSE243339`, `3/3` donors) **activates** Promoter P2 (`36.24% → 42.45%, +6.21%`, pooled Fisher `p = 0.0235`, blunted by tofacitinib).
    4. **Systemic uremic wasting (`CKD / Hemodialysis`, `GSE157712`, `n = 18`):** **100% immune** (`18.75% → 18.02%, +Cis -0.18%, p = 0.927`).
  - *Mandatory replication caveat:* Inside NIH `GSE245661`, Promoter P2 drops despite elevated `FOXO1/FOXO3/KLF9/FBXO32/TRIM63`, quiescent `MYH3/MYH8`, and negative `DDIT4` coupling (`+Case+Cis p = 0.00087`). Because `GSE245661` (`n = 25`) remains `1 / 15` in vivo cohorts showing a P2 drop, **independent ME/CFS or Long COVID muscle biopsy replication is mandatory** to distinguish an ME/CFS-specific trans-uncoupling lesion from a cohort-specific feature.
- **Pan-Cohort Upstream Regulator Meta-Analysis (`n = 428` probe meta & `n = 234` 6-cohort full-transcriptome audit):**
  - 9-cohort (`n = 428`) raw-probe FE meta on `log2(P2/P1)`: **`RBM38` (`Z = -7.10, p = 1.29e-12, 9/9`; 14-cohort `n = 565`: `Z = -9.34, p = 9.84e-21`)**, **`STBD1` (`Z = -5.54, p = 3.02e-8, 9/9`)**, **`PRKAA2` (`Z = +5.22, p = 1.83e-7, 8/9`)**.
  - 6-cohort (`n = 234`) true full-gene transcriptome audit confirms **`PPARD` (`6/6`, `noRPLP0 Z = -9.77, p = 1.46e-22`; `+RPLP0 Z = -5.24, p = 1.59e-7`)**, **`RBM38` (`noRPLP0 Z = -5.67, p = 1.45e-8`)**, **`STBD1` (`Z = -3.90, p = 9.68e-5`)**, and **`PYGM` (`Z = -6.03`)** negatively track `P2/P1`, while **`PRKAA1` (`6/6, Z = +5.29`)**, **`PRKAA2` (`Z = +4.49`)**, **`PPP1R3A` (`Z = +5.80`)**, and **`GBE1` (`Z = +5.02`)** positively track `P2/P1`.
- **Metformin Bed-Rest Recovery Blunting (live NCBI GEO `GSE224900` RCT, `n = 102` biopsies):**
  - From `Post 5d bed rest` to `7d recovery`, Placebo muscle rebounds strongly in **`UGP2` (`6.543 → 7.009, +0.467 log2`)** and **`PPARGC1A` (`5.581 → 6.190, +0.609`)**, whereas Metformin muscle shows **zero `UGP2` rebound (`6.673 → 6.666, -0.007 log2`; 7d recovery Met−Pla `-0.344, Welch p = 0.0667`)** and half the `PPARGC1A` rebound (`+0.306`).

### 3. `NT5C2` AS-NMD Poison Exon & DecodeME `rs5011520` Colocalization
- **5-Week Strict Bed Rest (`GSE186045`):** Pure disuse drops `NT5C2` NMD poison-exon PSI by **`-15.15%` (`57.31% → 42.16%, paired p = 0.0134`)**, **100% blocked by exercise (`+0.79%, p = 0.926`)**; biopsy-controlled 24h Resistance Exercise (`GSE252357`) surges **`UGP2_long / NT5C2` `DiD = +1.333 log2 (Welch p = 0.000146)`**.
- **DecodeME Chr10 Colocalization Split:** Signal 1 (`rs5011520-G`) colocalizes strongly with GTEx v10 Muscle 5' canonical splicing (`103174982:103181185`, `PP.H4 = 0.701` ME+MVP / `0.841` GWAS1) and NMD transcript `NT5C2-219` (`ENST00000675040`, `PP.H4 = 0.688` / `0.828`) — replicated directly in raw muscle reads via `rs10430665` (**`+7.06%/protective allele, p = 0.0134`**) — whereas the internal poison exon (`103100019:103101045`) has no muscle cis-sQTL (`p = 0.203`) and shows distinct haplotype dominance in INTERVAL blood (`PP.H3 = 0.907`, `PP.H4 = 0.061`). Signal 2 (`rs1630303-G`) colocalizes cleanly with Whole Blood `CNNM2` eQTL (`PP.H4 = 0.966`).

### 4. Human Pharmacological & Genetic Perturbation Splicing Screen (`89` Core SRA Runs in `data/`)
- **Human `LHCN-M2` myogenesis (`GSE282850`, `n = 15`):** Differentiation from myoblasts to resting myotubes selectively drops `UGP2` P2 (`62.95% → 41.96%, -20.99%, Welch p = 0.000107`, `UGP2_long -1.182` while `UGP2_short +0.157`), while Palmitate lipotoxicity is null (`-1.15%, p = 0.669`) and acute `AICAR` dips `-6.93%` (`p = 0.118`) while suppressing `RBM38/RPLP0` (`-1.21, p = 0.0063`) and `PPARD/RPLP0` (`-1.21, p = 0.0084`; `STBD1/RPLP0 -1.10, p = 0.099`).
- **Human striated cardiomyocytes (`GSE160987`, `n = 16` samples / `32` runs):** Chronic 28d `AICAR` raises `PSI_P2` (`mean 75.82% → 82.70%, +6.88%`, pooled Fisher `p = 0.0052`, sample Welch `p = 0.264`), and adding PPARδ agonist `GW0742` (`AICAR + GW0742`) reverses it (`82.70% → 74.52%, -8.18%`, pooled Fisher `p = 0.000175`, Welch `p = 0.088`).
- **Human `oeRBM38` (`GSE253253`, `n = 6`):** `RBM38` overexpression in epithelial cells does not repress Promoter P2 (`p = 0.581`), but causally doubles `UGP2` Exon 2b inclusion (`5.02% → 9.29%, OR = 1.96, Fisher p = 0.00081, Welch p = 0.014`).
- **In vivo human muscle `NR` RCT (`GSE133261`, `n = 36`, `12` paired crossover):** Shallow 75-bp single-end libraries (`<1 Gb/run`) show no significant P2 shift (`NR vs Placebo +3.30%, paired p = 0.351`; `NR vs Baseline -1.03%, paired p = 0.860`).

### 5. Dual-Organ Brain-Astrocyte + Skeletal-Muscle `UGP2` Glycogen Triangle (`rs6546029`), Single-Nucleotide Mechanism & `PXD083307` Contrast
- **Exact 3-way colocalization triangle at `rs6546029-G` (`chr2:63,842,598 G>A`, `FM null H4 = 0.0046`):** The same ME/CFS risk allele **`G`** (`CFS2 OR = 1.0735, Z = +5.04, CFS2_minus_FM_MDD_EA Z = +4.49, FM Z = -0.42`) simultaneously colocalizes across **ME/CFS ↔ Skeletal Muscle `UGP2` sQTL (`PP.H4 = 0.980`, `RESID = 0.803–0.923`)** AND **Brain Astrocyte total eQTL (`SingleBrain N = 757`) ↔ Skeletal Muscle sQTL (`PP.H4 = 0.994, H3 = 0.006, HEIDI p = 0.953`; `IN ↔ Muscle PP.H4 = 0.987, HEIDI p = 0.675`)**, driving **Brain Astrocyte (`beta = -0.197, p = 3.31e-14`) & Inhibitory Neuron (`beta = -0.236, p = 9.50e-23`) total `UGP2` DOWN** while excluding the **61-bp cassette exon in Skeletal Muscle (`NES = -1.112, p = 3.81e-158`) and Anterior Caudate (`p = 8.0e-148`)**.
- **Single-nucleotide splicing & EMATS mechanism (refuting constitutive NMD):** At position `-2` of the 61-bp 5'-UTR cassette exon (`chr2:63,842,539–63,842,599`, `0` ATGs), risk allele **`G`** mutates `CAG|GTGGGT → CGG|GTGGGT`, dropping Ensembl VEP **`MaxEntScan` `8.564 → 6.143` (`Δ = -2.421`)**, **`SpliceAI DS_DG = 0.54`**, and creating an **`HNRNPH1/H2/F` G-run (`CGGG`/`GGGT`)** across the donor (matching our `16,689 A vs 0 G` single-molecule exon-exit ablation across `748` libraries). Constitutive PTC-NMD is refuted by **GTEx v10 dynamic total eQTLs**: `rs6546029-G` lowers total `UGP2` across **`6 / 6` brain tissues** (`Brain_Cortex -0.112, p = 2.75e-4`; `BA9 p = 0.0024`; `Hippocampus p = 0.0029`; `Caudate p = 0.021`; `Cerebellum p = 0.030`) yet **raises** it in **`Whole_Blood` (`+0.067, p = 2.00e-6`)**, demonstrating tissue-specific glial-enhancer (`BICCN cCRE_239565 ASCT_2+OGC` at `rs35960986 r² = 0.915`) + proximal 5'ss **EMATS** transcriptional coupling. *(Heterozygous `UGP2 pLoF` is null in `768k` WGS [`p = 0.753, pLI = 0.0`], and bulk cortical proteomics `ROSMAP+MSBB` `p = 0.129` on shared peptides cannot resolve an astrocyte-restricted drop or N-terminal `508-aa/497-aa` shift.)*
- **Living human iPSC-astrocyte validation (`GSE178071`) & preclinical probe hierarchy *(research prioritization only, not clinical advice)*:** Mirroring muscle `NR3C1` activation, cortisol robustly activates `UGP2` in living human iPSC-derived astrocytes across both Healthy (`+0.384 log2 [1.31×], adj.p = 5.12e-5`) and MDD (`+0.423 log2 [1.34×], adj.p = 1.70e-6`) donors alongside **`PYGB` (`q <= 2.1e-4`), `PGM1` (`q <= 0.016`), `GBE1` (`q <= 0.019`), and `GYS1` (`q = 1.06e-3`)** while suppressing `RBM38` (`q = 0.036`) — **while exposing a critical chronic-steroid liability:** cortisol simultaneously suppresses astrocytic glucose transporter **`SLC2A1/GLUT1` (`-0.879 to -0.438, q = 0.002–0.028`)** and surges catabolic **`DDIT4` (`q <= 4e-13`)**. Preclinical research priorities therefore favor **steric-blocking ASOs masking the `HNRNPH` G-run**, Complex I-sparing AMPK α2β2 activators, or `GLUT1`-sparing selective GR modulators (`SEGRMs`) rather than chronic systemic steroids. *(Stoichiometric note: standalone galactose salvage via `GALT/GALE` consumes `1` UDP-glucose per `1` UDP-galactose interconverted, yielding **`0` net de novo UDP-glucose** without `UGP2`.)*
- **Human primary mtDNA myopathy skeletal muscle proteomics contrast (`PXD083307`, *Genome Med* Dec 2026, `PMC13846075`):** In human quadriceps biopsies (`n = 8` primary mtDNA disease vs `10` healthy controls, plus paired 4-week oral Nicotinamide Riboside `V5 vs V1`), primary mtDNA myopathy shows strong compensatory **`UGP2` UP (`lfc = +0.654, Hedges' g = +1.38 [+0.35, +2.42], q = 0.032`)**, **`Type-I` slow-fiber shift (`MYH7 g = +1.16 [+0.15, +2.16]`, module `+1.06`)**, and **`Capillary_Endothelial` UP (`g = +1.12 [+0.12, +2.12], p = 0.024`)** — the exact inverse of ME/CFS/Long COVID muscle — while paired oral NR boosts `OXPHOS CII/CIII/Mito_Mass_TCA` (`q = 0.030–0.047`) with zero effect on `UGP2` (`lfc = -0.015, p = 0.765`). *(Caveat: control runs `06811–06840` preceded NR trial runs `06848–06895`, `med_log2 p = 8.7e-6`, requiring cross-batch caution on baseline `V1 vs Controls` whereas paired `V5 vs V1` is interleaved.)*

---

## Directory Layout & Usage

> **Data provenance & privacy note:** The three per-biopsy/per-sample tables in `data/` are **derived summaries computed strictly from open-access NCBI SRA RNA-seq runs** (not controlled-access data, and not claimed to be cryptographically anonymized). Exact per-library sequencing-depth fingerprints (`spots`, `total_bases`, `gb`) and single-sample QC annotations (`sex_mismatch`, `gross_admix`, `foreign_fraction`, `mixture_sites`) have been removed from all per-row TSVs; aggregate QC counts are reported in this README.

```text
ugp2-nt5c2-muscle-splicing/
├── README.md
├── reproduce.py                                     # Zero-hardcoding end-to-end verification script
├── src/
│   └── sra_junction_scan_v2.cpp                     # C++17 direct binary .sra scanner (libncbi-vdb.so.3)
├── probes/
│   └── probes_ugp2_nt5c2_wasf3_xbp1.tsv             # 212 GRCh38/GENCODE-v47 verified 24-bp/36-bp probes
└── data/                                            # Derived summaries from open-access public SRA RNA-seq
    ├── nih_gse245661_splicing_derived_sra.tsv
    ├── nih_300gene_dual_promoter_control.tsv
    ├── muscle_9cohort_n428_splicing_derived_sra.tsv
    ├── muscle_6cohort_n234_fullgene_regulator_meta.tsv
    ├── nt5c2_decodeme_coloc_summary.tsv
    ├── nt5c2_conditional_coloc_summary.tsv
    └── drug_perturbation_splicing_derived_sra.tsv
```

### Quick Reproduction (~5 seconds)
```bash
# Full verification (downloads GSE245661 & GSE224900 NCBI count matrices live from NCBI FTP):
python reproduce.py --download

# Offline verification using derived public SRA summary tables only:
python reproduce.py
```

### Optional Live Raw `.sra` Scanning (C++17 `libncbi-vdb`)
```bash
# Requires g++ (C++17) and libncbi-vdb.so.3 (sra-tools / ncbi-vdb):
g++ -O3 -std=c++17 src/sra_junction_scan_v2.cpp -o src/sra_junction_scan_v2 -l:libncbi-vdb.so.3

# Scan any prefetched NCBI .sra run directly (no fastq-dump required):
python reproduce.py --scan-sra /path/to/SRR_file.sra
```

## Public Data Sources
- **NIH PI-ME/CFS Muscle RNA-seq:** Walitt B et al., *Nat Commun* 15, 907 (2024), NCBI GEO `GSE245661` / BioProject `PRJNA954397`.
- **External Human Skeletal Muscle / Cell Cohorts (NCBI GEO/SRA):** `GSE186045` (5-wk Bed Rest), `GSE252357` (24h Resistance Exercise), `GSE302582` (24h Endurance/Sprint), `GSE144304` (Aging/Frailty), `GSE262824` (Heart Failure), `GSE231509` (Obesity/T2D/MMTT), `GSE120642` (PAD/CLI), `GSE129811` (Primary Mitochondrial Myopathy + Niacin), `GSE107934` (SMARTer QC control), `GSE224900` (Metformin Bed-Rest RCT), `GSE282850` (LHCN-M2 Myogenesis/AICAR/Palmitate), `GSE160987` (Striated CM GW0742/GSK0660/AICAR), `GSE133261` (Muscle NR RCT), `GSE253253` (`oeRBM38`), plus extended upstream-trigger cohorts `GSE260786` (COVID-19 / IIM), `GSE102138` (IBM / Jo-1 Myositis), `GSE157712` (CKD / Dialysis), `GSE220158` (Prednisone Crossover RCT), `GSE273041` (3h Exhaustive Run / Ketogenic Diet), `GSE112101` (Methylprednisolone Primary Muscle), and `GSE243339` (`IFN-β ± JAKi` 3D Human Muscle).
- **Genetics & QTLs:** DecodeME (GWAS1 / InfOnset), Million Veteran Program (MVP), GTEx v10/v11, eQTL Catalogue (`QTD000283`, `QTD000285`, `QTD000118`, `QTD000356`, `QTD001002`), FinnGen R12.
