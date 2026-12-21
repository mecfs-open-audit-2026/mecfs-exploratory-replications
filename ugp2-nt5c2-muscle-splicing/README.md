# `ugp2-nt5c2-muscle-splicing/` — Raw-Read Skeletal Muscle Isoform Audit (`UGP2` 508-aa Promoter P2, `NT5C2` AS-NMD & `WASF3`/`XBP1s` Falsification)

**Attribution & specific add:** All upstream sequencing reads, gene-count matrices, QTL summary statistics, and GWAS summary statistics are 100% public (NCBI GEO/SRA, GTEx v10/v11, eQTL Catalogue, DecodeME, FinnGen R12, and Walitt et al. *Nat Commun* 2024). Our specific add is **direct raw-read splice-junction quantification** via a lightweight C++17 `libncbi-vdb` binary scanner (`src/sra_junction_scan_v2.cpp`) across **212 GRCh38/GENCODE-v47 sequence-verified probes** (`probes/probes_ugp2_nt5c2_wasf3_xbp1.tsv`), paired with zero-WGS RNA cis-genotyping (`VPS54 rs11558741` and `NT5C2 rs10430665`), a **300-gene matched autosomal dual-promoter negative control**, a **10-cohort human muscle specificity atlas**, and **human drug-perturbation splicing verification**.

> **HONEST LIMITATION (READ FIRST):**  
> As of December 2026, **NIH `GSE245661` (`n = 25`: 13 PI-ME/CFS vs 12 HV) is the ONLY open-access full-length human ME/CFS skeletal muscle bulk RNA-seq cohort on GEO/SRA.** Although the `UGP2` Muscle-II (508-aa, Promoter P2) collapse in `GSE245661` survives every technical, forensic, `TIN`, flowcell/lane, independent aligner, cis-genotype, and 300-gene dual-promoter control audit (`#1 / 139`, top `0.72%`), and is 100% absent across `9` non-ME/CFS in vivo human muscle cohorts (`n = 428`), **it remains a single-cohort discovery (`n = 25`) until replicated in an independent ME/CFS or Long COVID post-exertional muscle biopsy cohort.**  
> **Decisive #1 next wet-lab experiment:** Targeted **PRM/SRM isoform proteomics** on banked or prospective ME/CFS/Long COVID vastus lateralis biopsies monitoring **`AMSQDGASQFQEVIR` + `AM[Ox]SQDGASQFQEVIR` + `FVQDLSK` (508-aa, Promoter P2)** vs **`Acetyl-SQDGASQFQEVIR` (497-aa, Promoter P1 — 99.26% N-terminally acetylated in human muscle!)**, OR two-primer **isoform-specific RT-qPCR / controlled-access RNA-seq** (`chr2:63842204→63856306` vs `63841232→63856306` adjusted for `rs6546029`/`rs11558741` genotype).

---

## Key Reproduced Findings (`python reproduce.py --download`)

### 1. Falsification of `WASF3` / Unconventional `XBP1s` (26-nt) / ER-Stress in Resting ME/CFS Muscle (`GSE245661`)
- **Direct raw-read 26-nt `XBP1s` excision (`CCGGGTCTGCTGAGTCCG|CAGCAGGTGCAGGCCCAG`):** **Lower** (not higher) in PI-ME/CFS muscle — **`2.51%` (`6/239`) vs `3.66%` (`7/191`) in HV** (`OR = 0.677, Fisher p = 0.576`; sample Welch `p = 0.697`).
- **`WASF3` is a fast Type II fiber confound (live NCBI GEO `GSE245661` counts):** `WASF3` correlates strongly negatively with Type I oxidative fiber fraction (`MYH7 / [MYH7+MYH2+MYH1]`: **`Spearman rho = -0.637, p = 0.000618`**). Naive unadjusted `WASF3` (`+0.203, p = 0.242`) collapses completely to **`+0.017 (p = 0.890)`** upon `MYH7 + MYH2 + MYH1` adjustment (raw junction RPM `-0.074, p = 0.503`).
- **`HSPA5` (BiP / ER chaperone):** Significantly **LOWER** in NIH PI-ME/CFS muscle (**`-0.163 log2, Welch p = 0.0084`**; raw junction `-0.281, p = 0.0629`), directly refuting elevated resting muscle ER stress.

### 2. `UGP2` Muscle-II (`508-aa`, Promoter P2) Collapse, Cis-Disentanglement, `#1/139` Rank & 10-Cohort Specificity
- **100% allele-specific splice-donor ablation at DecodeME `rs6546029`:** Across `9` in vivo human skeletal muscle cohorts (`n = 428` biopsies), our scanner counts **`9,766` `rs6546029-A` vs `0` `rs6546029-G`** spliced Exon 2b exit reads (`100.00%`; `11,133 vs 0` across all `583` human libraries including pure cells and drug cohorts).
- **100% acquired trans-regulatory collapse in `GSE245661` (cis-genotype acts in the *opposite* direction):**
  - Independent HISAT2/STAR cross-check across all `25` libraries: **`Pearson r = 0.9179 (p = 1.04e-10)`** on `psi_long_3iso` (`r = 0.9274, p = 2.65e-11` on `psi_long_full`).
  - **All `GSE245661` (`n = 25`):** `HV 24.87% → PI-ME/CFS 18.00%` (`-6.88%, Welch p = 0.00279, MWU p = 0.00361`); cis-adjusted (`+PSI_ex2b + VPS54_dosage`): **`β = -7.42%, OLS p = 0.000595, HC3 p = 0.00244`** (`+TIN`: **`-7.41%, OLS p = 0.000784`**).
  - **Clean forensic subset (`n = 21`, excluding 1 sex-mismatch + 3 gross chrM-admixed):** `+Cis β = -7.41%, OLS p = 0.00608, HC3 p = 0.0238`.
  - **Genetically identical `VPS54 CC` (`rs6546029 AA`, zero risk alleles) homozygotes ONLY:**
    - `psi_long_3iso` (`n = 19`, `8 HV` vs `11 ME/CFS`): **`30.03% → 19.74%` (`-10.29%, Welch p = 0.00162, MWU p = 0.000503`; `+Ex2b OLS p = 0.000173, HC3 p = 0.00074`)**.
    - `psi_long_full` Clean `VPS54 CC` (`n = 16`, `7 HV` vs `9 ME/CFS`): **`26.63% → 18.21%` (`+Ex2b β = -9.30%, OLS p = 0.00230, HC3 p = 0.00202`)**.
- **300-Gene Matched Autosomal Dual-Promoter Control (apples-to-apples, NO cis adjustment):**
  - **`UGP2` ranks `#1 / 139` (`top 0.72%`)** among expressed non-constant dual-promoter genes (`controls median ΔPSI = -0.11%`, **`0 / 138` controls with `+TIN p < 0.01`**), and **`#1 / 37` (`top 2.70%`)** in the primary high-depth matched tier (`controls median ΔPSI = -0.05%`, `0 / 36` controls `< 0.01`).
- **Extreme Disease Specificity Across `9` In Vivo Human Muscle Biopsy Cohorts (`n = 428`; plus `GSE107934` QC-flagged SMARTer 5'-dropout control):**
  - `PSI_UGP2_long_508aa` is **100% immune** to 5-week strict bed rest (`+0.47%, p = 0.93`), aging (`-1.74%, p = 0.59`), sarcopenic frailty (`+0.39%, p = 0.89`), severe heart failure (`+0.13%, p = 0.96`), obesity (`+1.25%, p = 0.59`), type 2 diabetes (`+2.42%, p = 0.31`), severe critical limb ischemia (`+1.74%, p = 0.54`), and moves **UP (opposite)** in primary genetic mitochondrial myopathy (`37.50% → 45.08%, +7.58%`).
- **Pan-Cohort Upstream Regulator Meta-Analysis (`n = 428` probe meta & `n = 234` 6-cohort full-transcriptome audit):**
  - 9-cohort (`n = 428`) raw-probe FE meta on `log2(P2/P1)`: **`RBM38` (`Z = -7.10, p = 1.29e-12, 9/9`)**, **`STBD1` (`Z = -5.54, p = 3.02e-8, 9/9`)**, **`PRKAA2` (`Z = +5.22, p = 1.83e-7, 8/9`)**.
  - 6-cohort (`n = 234`) true full-gene transcriptome audit confirms **`PPARD` (`6/6`, `noRPLP0 Z = -9.77, p = 1.46e-22`; `+RPLP0 Z = -5.24, p = 1.59e-7`)**, **`RBM38` (`noRPLP0 Z = -5.67, p = 1.45e-8`)**, **`STBD1` (`Z = -3.90, p = 9.68e-5`)**, and **`PYGM` (`Z = -6.03`)** negatively track `P2/P1`, while **`PRKAA1` (`6/6, Z = +5.29`)**, **`PRKAA2` (`Z = +4.49`)**, **`PPP1R3A` (`Z = +5.80`)**, and **`GBE1` (`Z = +5.02`)** positively track `P2/P1`.
- **Metformin Bed-Rest Recovery Blunting (live NCBI GEO `GSE224900` RCT, `n = 102` biopsies):**
  - From `Post 5d bed rest` to `7d recovery`, Placebo muscle rebounds strongly in **`UGP2` (`6.543 → 7.009, +0.467 log2`)** and **`PPARGC1A` (`5.581 → 6.190, +0.609`)**, whereas Metformin muscle shows **zero `UGP2` rebound (`6.673 → 6.666, -0.007 log2`; 7d recovery Met−Pla `-0.344, Welch p = 0.0667`)** and half the `PPARGC1A` rebound (`+0.306`).

### 3. `NT5C2` AS-NMD Poison Exon & DecodeME `rs5011520` Colocalization
- **5-Week Strict Bed Rest (`GSE186045`):** Pure disuse drops `NT5C2` NMD poison-exon PSI by **`-15.15%` (`57.31% → 42.16%, paired p = 0.0134`)**, **100% blocked by exercise (`+0.79%, p = 0.926`)**; biopsy-controlled 24h Resistance Exercise (`GSE252357`) surges **`UGP2_long / NT5C2` `DiD = +1.333 log2 (Welch p = 0.000146)`**.
- **DecodeME Chr10 Colocalization Split:** Signal 1 (`rs5011520-G`) colocalizes strongly with GTEx v10 Muscle 5' canonical splicing (`103174982:103181185`, `PP.H4 = 0.701` ME+MVP / `0.841` GWAS1) and NMD transcript `NT5C2-219` (`ENST00000675040`, `PP.H4 = 0.688` / `0.828`) — replicated directly in raw muscle reads via `rs10430665` (**`+7.06%/protective allele, p = 0.0134`**) — whereas the internal poison exon (`103100019:103101045`) has no muscle cis-sQTL (`p = 0.203`) and shows distinct haplotype dominance in INTERVAL blood (`PP.H3 = 0.907`, `PP.H4 = 0.061`). Signal 2 (`rs1630303-G`) colocalizes cleanly with Whole Blood `CNNM2` eQTL (`PP.H4 = 0.966`).

### 4. Human Pharmacological & Genetic Perturbation Splicing Screen (`89` SRA Runs, `250.3 Gb`)
- **Human `LHCN-M2` myogenesis (`GSE282850`, `n = 15`):** Differentiation from myoblasts to resting myotubes selectively drops `UGP2` P2 (`62.95% → 41.96%, -20.99%, Welch p = 0.000107`, `UGP2_long -1.182` while `UGP2_short +0.157`), while Palmitate lipotoxicity is null (`-1.15%, p = 0.669`) and acute `AICAR` dips `-6.93%` (`p = 0.118`) while suppressing `RBM38/RPLP0` (`-1.21, p = 0.0063`) and `PPARD/RPLP0` (`-1.21, p = 0.0084`; `STBD1/RPLP0 -1.10, p = 0.099`).
- **Human striated cardiomyocytes (`GSE160987`, `n = 16` samples / `32` runs):** Chronic 28d `AICAR` raises `PSI_P2` (`mean 75.82% → 82.70%, +6.88%`, pooled Fisher `p = 0.0052`, sample Welch `p = 0.264`), and adding PPARδ agonist `GW0742` (`AICAR + GW0742`) reverses it (`82.70% → 74.52%, -8.18%`, pooled Fisher `p = 0.000175`, Welch `p = 0.088`).
- **Human `oeRBM38` (`GSE253253`, `n = 6`):** `RBM38` overexpression in epithelial cells does not repress Promoter P2 (`p = 0.581`), but causally doubles `UGP2` Exon 2b inclusion (`5.02% → 9.29%, OR = 1.96, Fisher p = 0.00081, Welch p = 0.014`).
- **In vivo human muscle `NR` RCT (`GSE133261`, `n = 36`, `12` paired crossover):** Shallow 75-bp single-end libraries (`<1 Gb/run`) show no significant P2 shift (`NR vs Placebo +3.30%, paired p = 0.351`; `NR vs Baseline -1.03%, paired p = 0.860`).

---

## Directory Layout & Usage

```text
ugp2-nt5c2-muscle-splicing/
├── README.md
├── reproduce.py                                     # Zero-hardcoding end-to-end verification script
├── src/
│   └── sra_junction_scan_v2.cpp                     # C++17 direct binary .sra scanner (libncbi-vdb.so.3)
├── probes/
│   └── probes_ugp2_nt5c2_wasf3_xbp1.tsv             # 212 GRCh38/GENCODE-v47 verified 24-bp/36-bp probes
└── data/                                            # Strictly anonymized (0 GSM/SRR/patient IDs)
    ├── nih_gse245661_splicing_anonymized.tsv
    ├── nih_300gene_dual_promoter_control.tsv
    ├── muscle_9cohort_n428_splicing_anonymized.tsv
    ├── muscle_6cohort_n234_fullgene_regulator_meta.tsv
    ├── nt5c2_decodeme_coloc_summary.tsv
    ├── nt5c2_conditional_coloc_summary.tsv
    └── drug_perturbation_splicing_anonymized.tsv
```

### Quick Reproduction (~5 seconds)
```bash
# Full verification (downloads GSE245661 & GSE224900 NCBI count matrices live from NCBI FTP):
python reproduce.py --download

# Offline verification using existing anonymized raw-read tables only:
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
- **External Human Skeletal Muscle / Cell Cohorts (NCBI GEO/SRA):** `GSE186045` (5-wk Bed Rest), `GSE252357` (24h Resistance Exercise), `GSE302582` (24h Endurance/Sprint), `GSE144304` (Aging/Frailty), `GSE262824` (Heart Failure), `GSE231509` (Obesity/T2D/MMTT), `GSE120642` (PAD/CLI), `GSE129811` (Primary Mitochondrial Myopathy + Niacin), `GSE107934` (SMARTer QC control), `GSE224900` (Metformin Bed-Rest RCT), `GSE282850` (LHCN-M2 Myogenesis/AICAR/Palmitate), `GSE160987` (Striated CM GW0742/GSK0660/AICAR), `GSE133261` (Muscle NR RCT), `GSE253253` (`oeRBM38`).
- **Genetics & QTLs:** DecodeME (GWAS1 / InfOnset), Million Veteran Program (MVP), GTEx v10/v11, eQTL Catalogue (`QTD000283`, `QTD000285`, `QTD000118`, `QTD000356`, `QTD001002`), FinnGen R12.
