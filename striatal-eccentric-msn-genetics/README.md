# `striatal-eccentric-msn-genetics/` — Striatal `Eccentric MSN` (`CASZ1+ OTOF+ OPRM1+ FOXP2+ DRD1+`) Polygenic Architecture, 3-Biobank Replication, Full Errors-in-Variables Disattenuation & Striatal Target Safety Audit

**Plain-English bottom line:** After subtracting shared fibromyalgia (`FM`), major depression (`MDD`), educational attainment (`EA4`), and biobank volunteer-participation (`PART_MHQ` / `PART_UKB`) genetics, **striatal eccentric medium spiny neurons (`Eccentric MSN`, `CASZ1+ OTOF+ OPRM1+ FOXP2+ TSHZ1+ DRD1+ TAC1+` striosome-like effort-gating projection neurons)** are the **#1-ranked and sole surviving human brain cell class (`BH-FDR < 0.05`)** in the 3.3M-cell Siletti human brain atlas. This module provides end-to-end reproducible verification of four decisive adversarial tests:

1. **Cross-Country 3-Biobank Replication (`UK` + `US` + `Finland`, 100% independent cohorts):** `Eccentric MSN` ranks **`#1 / 31`** independently in **UK `DecodeME`** (`Z = +3.20, P = 6.99e-4, FDR = 0.0217`) AND **`#1 / 31`** independently in **US `MVP` CFS ONLY** (`3,891` cases / `439,202` controls; `Z = +2.85, P = 0.00221`), moves positive in **Finland `FinnGen R13` PVFS** (`314` cases / `460,581` controls; `Z = +1.32, P = 0.093`), replicates in **100% non-UK biobanks alone** (`US + Finland Z_FE = +2.93, P = 0.00169`), and reaches **`Z_FE = +4.21 (P = 1.29e-5, FDR = 0.00040, I² = 14.9%, P_het = 0.309)`** across all three countries. Within DecodeME, signal concentrates in **infectious-onset** (`Z = +2.27, P = 0.0118`) vs non-infectious (`Z = -0.30, P = 0.617`) and **female** (`Z = +2.73`) vs underpowered **male** (`Z = +0.02`, `mean χ² = 1.009`), while male-predominant US MVP (`Z = +2.85`) rules out a female-only effect.
2. **100% Full Errors-in-Variables (EIV) Disattenuation & `22 / 22` Chromosome Stability:** Because `FM` (`R = 0.309`), `MDD` (`R = 0.385`), `EA4` (`R = 0.576`), and `PART_MHQ`/`PART_UKB` (`R = 0.380`) have finite gene-level reliability, standard conditional `MAGMA` (`condZ`) under-corrects their slopes. In the exact MAGMA zero-LD-block `R⁻¹/²` whitened eigenbasis (empirically verified to yield unit null variance `Var = 0.996` on `FinnGen R13 PVFS`), removing **100% of measurement-error attenuation (`κ = 1.00`, unregularized positive-definite `Σ_true = Σ_obs − Ω_err`, including exact GenomicSEM LDSC squared-intercept overlap covariance)** increases `θ_FM` `5.3×` (`+0.069 → +0.369`) yet leaves `Eccentric MSN` virtually untouched (`97.2%` of slope retained: **`β_EIV = 1.790`, Fuller sandwich `Z = 3.671, P = 1.21e-4, FDR31 = 0.00374 [#1/31]`**, **22-chromosome LOCO jackknife `Z = 3.913, P_t21 = 4.00e-4`**, **1,000 independent zero-LD-block bootstraps `Z = 4.068, empirical P = 0.000999, FDR31 = 0.00068 [#1/31]`**, and **`22 / 22` chromosomes individually `P ≤ 0.00116`**). Adding `PART_MHQ + PART_UKB` (5-trait full EIV) yields **`Z_sand = 3.638, Z_jack22 = 3.834, Z_boot = 4.079, FDR31 = 0.00077 (#1/31)`**. Full EIV also clears `P < 0.002` independently in **UK `DecodeME`** (`Z_sand = 3.087, Z_jack22 = 3.240, 22/22 chr`), **US `MVP` ONLY** (`Z_sand = 2.933, Z_jack22 = 2.891, 22/22 chr`), **DecodeME infectious-onset** (`Z_sand = 2.946`), and **4-cluster striatal `CASZ1+` core `222/223/224/226`** (`Z_sand = 3.402, Z_boot = 4.023, 22/22 chr`), and remains `P < 0.01` even under conservative no-GLS 5-SD OLS EIV (`Z_sand = 2.332, P = 0.00986, 22/22 chr`).
3. **Polygenic Breadth, Gene-Length Immunity & 5 Independent Non-Siletti Brain Atlases:** Across `60` supercluster-level (+ `6` striatal cluster-level = `66` total) real `MAGMA v1.10` torture tests, `Eccentric MSN` strengthens with explicit `log₁₀(length)` (`Z = 3.735, FDR = 0.0029`) and after excluding ALL `154` genes with `P < 1e-3` (`Z = 3.758, FDR = 0.0027`), survives excluding all `3,120` top-20% longest genes (`FDR = 0.0258, #1`), all `2,919` genes `> 100 kb` (`FDR = 0.0488, #1`), and all `8` famous giant/lead genes (`FDR = 0.0046, #1`), and spans **`48` independent `> 2 Mb` genomic loci** enriched for striosome identity (`M7: OR = 54.0, FDR = 0.0003`) and `DA/cAMP/PKA/DARPP-32` (`M1: OR = 11.3, P = 1.5e-4`). Across **5 external non-Siletti brain atlases**, striatal `eSPN`/`D1-Striosome`/`MSN` ranks **`#1`** at nominal `P < 0.05` in **Konopka 2025 human/mammalian dorsal striatum** (`ALL__eSPN #1/14, P = 0.0110`; `SPN__eSPN #1` within SPNs `P = 0.0461`), **Saunders 2018 9-region DropViz** (`STR_dSPN_D1_Striosome_Patch #1/24, P = 0.0438`; all 3 canonical striatal SPN classes `#1–#3/24`, all negative in MDD), **Zeisel 2018 whole CNS** (`Telencephalon.projecting.inhibitory.neurons #1/39, P = 0.0183`; `MSN3 #2`, `MSN4 #3`, `CASZ1+ OTOF+ OPRM1+ TSHZ1+ MSN5 #16/265, P = 0.0497`), and **GTEx v10 bulk `Nucleus accumbens`** (`#1/13` brain regions conditioned on `Brain_Cortex`, `ME_all Z = +1.841, P = 0.0328`), with a transparent mixed result in **Tran 2021** within-region binary marker sets (`NAc__MSN.D1_B` `#1` among NAc MSNs after `PanNeuron` conditioning at `P = 0.098`, behind `sACC__Excit_C` and `AMY__Inhib_E`).
4. **Translational & Safety Discipline (`GPR22` Cardiac Blocker Downgrade vs `PDE1B` Bridge + NIH Drug-Free CSF/EEfRT):** Strictly drug-free NIH CSF HPLC catecholamines preserve presynaptic `HVA` (`-0.06 SD, P = 0.88`) and `DOPAC/DOPA` (`-0.05 SD, P = 0.89`)—diverging sharply from Parkinson's disease (`DOPAC -1.27 SD, P = 3.2e-7`)—while Cliff-purged NIH CSF Metabolon shows reduced `5-HIAA` (`-1.38 SD, FDR = 0.049`) and elevated `HVA/5-HIAA` (`+1.28 SD, FDR = 0.031`), and exploratory **`CSF cAMP` (`r = +0.532, P = 0.013, perm P = 0.010, n = 23`)** tracks effort preference (`EEfRT`). Conversely, soluble CSF proteomics is **null** across both NIH SomaScan and Bragée `PXD076216`. On therapeutic targets, **`GPR22` (`chr7q22.3`) is explicitly downgraded** (nested inside a `COG5` intron in `r² = 1.000` LD with Osteoarthritis `rs3815148`, co-regulating `COG5`/`HBP1`/`PRKAR2B`, bulk-cortex vs striatum eQTL direction flip, **`3.3×` higher expression in Heart LV [`13.2 TPM`] than NAcc [`4.0 TPM`]**, `Gpr22-/-` pressure-overload heart failure in mice, and FinnGen R13 `↑ GPR22` protection against hypertension `P = 2.1e-4` and HF+CHD `P = 0.0061`). Among clinical-stage striatal modulators, **`PDE1B` (`lenrispodun / ITI-214`, Phase 2 PD & HF)** provides the cleanest cardiac-safe circuit-to-genetics bridge (`Z_CFS2 = 2.55, Z_DEP = -0.19`, **`59.4×` NAcc/Heart LV selectivity [`566.9 vs 9.6 TPM`]**), framed strictly as a **circuit-level hypothesis** rather than direct cis-GWAS drug repurposing. See also companion open-chromatin/HLA/eQTL and `GenomicSEM` partition modules [`../neuronal-heritability-and-eqtls/`](../neuronal-heritability-and-eqtls/) and [`../decodeme-partition-and-nulls/`](../decodeme-partition-and-nulls/).

---

> **HONEST LIMITATIONS (READ FIRST):**
> 1. **Continuous specificity vs binary cutoffs & untruncated outliers:** The strongest EIV signals (`Z = 3.67–4.07, FDR = 0.00068–0.00374`) use MAGMA's standard continuous specificity with `±5 SD` Winsorization and `R⁻¹/²` LD-whitening (`var_null = 0.996`). Under a coarse binary top-10% gene-set cutoff, full GLS EIV is modest (`Z = 1.69–1.79, P = 0.033–0.046`); under naive untruncated OLS without `±5 SD` Winsorization, extreme `>10 SD` specificity outliers deflate the slope (`Z_jack22 = 1.51, P_boot = 0.058`), whereas `±5 SD` Winsorized OLS without GLS still clears `P < 0.01` (`Z_sand = 2.33, P = 0.00986, 22/22 chr`).
> 2. **External atlas power:** None of the five external non-Siletti atlases clears multiple-testing `BH-FDR < 0.05` on its own (`P = 0.008–0.046` nominal `#1` rankings in Konopka 2025, Saunders 2018, Zeisel 2018, and GTEx v10 `NAcc`), mouse Saunders `STR_eSPN` ranks `#9/24` while mouse `D1-Striosome (Patch)` ranks `#1/24` (consistent with primate-human `eSPN` specialization), and Tran 2021 within-region binary sets rank `sACC__Excit_C` and `AMY__Inhib_E` ahead of `NAc__MSN.D1_B`.
> 3. **Small sample sizes for FinnGen R13 PVFS & NIH CSF `cAMP ↔ EEfRT`:** `FinnGen R13 G6_POSTVIRFAT` has `314` cases (`Z = +1.32, P = 0.093`, positive directional consistency only), and NIH drug-free `CSF cAMP ↔ EEfRT` (`n = 23, r = +0.532, P = 0.013, FDR = 0.10–0.20`) is exploratory and requires prospective replication.
> 4. **Zero cis-GWAS approved CNS drugs:** `9 / 11` clinical-stage striatal circuit modulators (`DRD1, ADORA2A, OPRM1, GPR6, PDE10A, CHRM4, GPR88, ADORA1, GRM5`) have zero direct ME/CFS cis-GWAS support; `PDE1B` (`Z_CFS2 = 2.55`) is only suggestively aligned.

---

## Summary Tables Reproduced by `reproduce.py`

### 1. Cross-Cohort & 3-Biobank Independent Meta-Analysis (`MAGMA v1.10`: `AvgExpr + PanNeuron + Z_FM + Z_DEP + Z_EA4 + log₁₀(Length)`)

| Cohort / Meta-Analysis | Cases / Controls | `EMSN` β (SE) | `EMSN` Z | `EMSN` P | `FDR` (31 SC) | Rank / 31 |
|---|---|---:|---:|---:|---:|---:|
| **UK `DecodeME All`** | 15,579 / 259,909 | +1.668 (0.522) | **+3.196** | `6.99e-4` | **0.0217** | **#1** |
| **US `MVP CFS` ONLY** *(100% independent)* | 3,891 / 439,202 | +1.414 (0.497) | **+2.847** | `2.21e-3` | 0.0686 | **#1** |
| **Finland `FinnGen R13 PVFS` ONLY** *(100% independent)* | 314 / 460,581 | +0.637 (0.482) | **+1.320** | `9.34e-2` | 0.2632 | #11 |
| **100% Non-UK Meta (`US MVP` + `FI FinnGen`)** | 4,205 / 899,783 | +1.014 (0.346) | **+2.930** | **`1.69e-3`** | — | **#1** |
| **3-Biobank IVW Meta (`UK` + `US` + `FI`)** | **19,784 / 1,159,692** | **+1.214 (0.288)** | **+4.208** | **`1.29e-5`** | **`0.00040`** | **#1** (`I² = 14.9%`, `P_het = 0.309`) |
| UK `DecodeME InfOnset` vs `NonInf` | Inf / NonInf | +1.163 vs -0.150 | **+2.265** vs -0.297 | `0.0118` vs `0.617` | 0.135 vs 0.819 | #2 vs #23 (`P_het = 0.068`) |
| UK `DecodeME Female` vs `Male` | F / M | +1.414 vs +0.008 | **+2.733** vs +0.016 | `0.0031` vs `0.493` | 0.097 vs 0.936 | #1 vs #13 (`P_het = 0.049`; US MVP ~90% male = **+2.847**) |

### 2. Full Errors-in-Variables (EIV) Disattenuation Proof (`MAGMA` Zero-LD-Block `R⁻¹/²` Whitening, `var_null = 0.996`)

| EIV Model (`κ = 1.00` = 100% noise-free covariate subtraction) | `β_EIV` | `Z_sand` (`P`) | `Z_jack22` (`P_t21`) | `Z_boot1000` (`emp P`) | `22-Chr LOCO` (`min Z`) | `min eig(Σ_true)` |
|---|---:|---:|---:|---:|---:|---:|
| `CFS2_META` 3-trait `κ = 0.00` (baseline `condZ`) | 1.841 | 4.046 (`2.6e-5`) | 4.191 (`2.1e-4`) | 4.183 (`0.0010`) | **22/22** (`3.47`) | 1.107 |
| **`CFS2_META` 3-trait `κ = 1.00` (FULL EIV, unreg PD)** | **1.790** | **3.671 (`1.2e-4`)** | **3.913 (`4.0e-4`)** | **4.068 (`0.0010`)** | **22/22** (`3.05`) | **+0.107** |
| **`CFS2_META` 3-trait `κ = 1.00` + exact LDSC overlap** | **1.790** | **3.673 (`1.2e-4`)** | **3.917 (`4.0e-4`)** | **4.073 (`0.0010`)** | **22/22** (`3.05`) | **+0.108** |
| **`CFS2_META` 5-trait (`+PART_MHQ+PART_UKB`) + LDSC overlap** | **1.780** | **3.638 (`1.4e-4`)** | **3.834 (`4.8e-4`)** | **4.079 (`0.0010`)** | **22/22** (`2.95`) | **+0.081** |
| **UK `DecodeME All` 3-trait `κ = 1.00` FULL EIV** | **1.534** | **3.087 (`1.0e-3`)** | **3.240 (`2.0e-3`)** | **3.620 (`0.0010`)** | **22/22** (`2.52`) | +0.107 |
| **US `MVP CFS` ONLY 3-trait `κ = 1.00` FULL EIV** | **1.304** | **2.933 (`1.7e-3`)** | **2.891 (`4.4e-3`)** | **2.826 (`0.0030`)** | **22/22** (`2.19`) | +0.107 |
| **Striatal `CASZ1+` 4-Cluster Core (`222/223/224/226`) `κ = 1.00`** | **20.23** | **3.402 (`3.3e-4`)** | **3.438 (`1.2e-3`)** | **4.023 (`0.0010`)** | **22/22** (`2.84`) | +0.107 |
| Conservative No-GLS 5-SD OLS EIV (`κ = 1.00`) | 1.390 | 2.332 (`9.9e-3`) | 2.104 (`0.0238`) | 2.372 (`0.0070`) | **22/22** (`1.76`) | +0.221 |

---

## Directory Layout & Quick Reproduction (~3 seconds)

```text
striatal-eccentric-msn-genetics/
├── README.md
├── reproduce.py                                     # Zero-hardcoding live verification script
├── requirements.txt                                 # numpy, pandas, scipy
└── data/                                            # Compact anonymized summary tables (~1.18 MB total)
    ├── gene_level_magma_siletti_matrix.tsv.gz       # 15,591 autosomal genes x MAGMA Zs & Siletti specificities
    ├── ldsc_intercept_matrix.tsv                    # GenomicSEM LDSC cross-trait intercepts
    ├── magma_gls_eiv_ladder.tsv                     # 21-model MAGMA-exact zero-LD-block GLS EIV ladder
    ├── magma_gls_eiv_22chr_loco.tsv                 # 22/22 per-chromosome LOCO jackknife under full GLS EIV
    ├── siletti31_gls_full_eiv_ranking.tsv           # All 31 Siletti superclusters ranked under full GLS EIV
    ├── siletti31_cross_cohort_magma.tsv             # Real MAGMA v1.10 across 8 cohorts x 31 superclusters
    ├── striatal_subclusters_cross_cohort.tsv        # Real MAGMA v1.10 across 8 cohorts x striatal subclusters
    ├── siletti_striatal_clusters_markers.tsv        # Siletti striatal anatomy & canonical marker CPMs
    ├── emsn_60run_magma_torture_test.tsv            # 40 robustness + 20 single-gene jackknife MAGMA v1.10 runs
    ├── emsn_striatal_pathway_modules.tsv            # 10 striatal signaling modules (MAGMA condZ + Fisher OR)
    ├── independent_5atlas_replication.tsv           # 5 external non-Siletti brain atlas MAGMA replications
    ├── nih_csf_catecholamines_eefrt_summary.tsv     # Strictly aggregate NIH drug-free CSF / EEfRT summary stats
    └── gpr22_cardiac_audit_and_pde1b_bridge.tsv     # chr7q22.3 GPR22 cardiac audit vs clinical striatal targets
```

```bash
pip install -r requirements.txt
python3 reproduce.py
```

## Public Upstream Data Sources
- **GWAS Summary Statistics:** DecodeME GWAS-1 (`All`, `InfOnset`, `NonInf`, `Female`, `Male`; Boutin et al., *medRxiv* 2025, OSF `rgqs3`), US Million Veteran Program CFS (`GCST90479178`, `3,891 / 439,202`), Finland FinnGen R13 `G6_POSTVIRFAT` (`314 / 460,581`), Fibromyalgia 2026, Howard et al. MDD, Okbay et al. (2022) `EA4` (`GCST90029013`), UKB participation (`PART_MHQ`, `PART_UKB`), 1000 Genomes Phase 3 EUR LD panel, `MAGMA v1.10` (de Leeuw et al., *PLoS Comput Biol* 2015).
- **Human & Mammalian Brain Atlases:** Siletti et al. (*Science* 2023, 3.3M adult human brain nuclei), Buyukkahraman / Konopka Lab (*Nat Commun* 2025, `GSE293075` / UCSC `mammal-striatum-evo`), Saunders et al. (*Cell* 2018, DropViz `GSE116470`, MGI 1:1 mouse-human orthologs `HOM_MouseHumanSequence.rpt`), Zeisel et al. (*Cell* 2018, whole nervous system), Tran et al. (*Neuron* 2021, LIBD human 5-region reward circuitry), and GTEx v10 (13 human brain regions / 54 tissues).
- **Clinical Neurochemistry, eQTLs & Target Safety:** Walitt et al. (*Nat Commun* 2024, NIH PI-ME/CFS CSF catecholamines, Metabolon & EEfRT), Aregawi/Goldstein CSF HPLC reference, SingleBrain 757-donor sn-eQTLs (Zenodo `14908182`), GTEx v10 SuSiE eQTLs, eQTL Catalogue r8, Open Targets Platform v4, FinnGen R13 PheWAS, IMPC/MGI knockout phenotypes, Adams et al. (2008, PMID `18539757`), and PMID `38816768`.
