# Immune Complexes, HLA Bifurcation, Rare-Variant WES, Sleep Variability, and KMO CSF Chemistry

Standalone **Tier A (100% public data)** reproduction suite for five exploratory and replication genetics/proteomics audits. No controlled-access matrices, participant identifiers, or hardcoded result tables are included.

## Quick start

```bash
python reproduce.py --check all \
  --cic-dir /path/to/PXD065439 \
  --aou-hla-zip /path/to/mecfs-aou-hla-additive.zip \
  --finngen-manifest /path/to/finngen_r13_manifest.tsv \
  --finngen-pvfs /path/to/finngen_R13_G6_POSTVIRFAT.gz \
  --wes-dir /path/to/genebass_parquets \
  --sleep-sd-dir /path/to/variance50_public \
  --central-cache /path/to/hapmap3_aligned_cache \
  --ld-ref-dir /path/to/eur_ld_ref \
  --kmo-dir /path/to/kmo_public
```

Individual sub-checks run with `--check cic|hla|wes|sleep-sd|kmo-csf`. Multi-100-MB public archives are not auto-downloaded; obtain them directly from their public repositories:
- **`cic`**: PRIDE `PXD065439` (`summary.txt`, `proteinGroups.txt`).
- **`hla`**: All of Us HLA PheWAS additive summary statistics zip (`NS_326.1` MS, `SS_807.1` CFS, `MS_700.11` SLE); FinnGen R13 `G6_POSTVIRFAT` (`314` cases / `460,581` controls).
- **`wes`**: Genebass UK Biobank 394,841 WES gene-burden parquets (`CFS_20002_1482`, `G93_Brain_PVFS`; `missense|LC`, `pLoF|missense|LC`, `pLoF`, `synonymous`).
- **`sleep-sd`**: Public aligned HapMap3 summary-stat vectors for [DecodeME](https://osf.io/rgqs3/), fibromyalgia ([GCST90838615](https://www.ebi.ac.uk/gwas/studies/GCST90838615)), [Jones et al. 2019](https://doi.org/10.1038/s41467-019-09576-1) UKB wrist sleep duration/SD, shift work, and 1000G EUR `l2.M_5_50` reference files.
- **`kmo-csf`**: Public harmonised GWAS summary statistics from [Wang et al. 2024](https://doi.org/10.1038/s41588-024-01973-7), [Reus et al. 2025](https://doi.org/10.1038/s41380-025-02934-0), [CLSA 2023](https://doi.org/10.1038/s41588-022-01270-1), [GTEx v10 API](https://gtexportal.org/home/datasets/), and [DecodeME](https://osf.io/rgqs3/).

## Sub-checks, status, and reproduced public results

| Sub-check | Status | Significance threshold | Key reproduced findings |
|---|---|---|---|
| `cic` | **Exploratory** (batch-quarantined proteomics) | BH FDR `< 0.05` across tested proteins (`195` ME, `175` PCSCFS, `199` pooled) | **Quarantined batches:** `1380` (`3` ME-only) and `1493` (`11` MS-Control-only) excluded from HC comparisons; balanced batches `1336/1367/1481` retained (`783` raw → `685` clean protein groups). **`FCN3` (`O75636-2`):** ME vs HC `lfc=+0.788`, `p=0.00172`, `FDR=0.0855` (IgG-norm `lfc=+1.056`, `FDR=0.0219`); PCSCFS vs HC (`b1481`) `lfc=+1.058`, `p=4.18e-5`, `FDR=0.00254`; Pooled `lfc=+0.899`, `FDR=0.00831` (IgG-norm `lfc=+1.310`, `FDR=1.02e-4`). **`IGLV2-11` (`P01706`):** PCSCFS vs HC `lfc=+1.654`, `p=2.92e-9`, `FDR=5.11e-7`; ME vs HC **null** (`lfc=+0.203`, `p=0.407`, `FDR=0.817`). Top pooled IgG-norm hits include `C4A` (`FDR=3.66e-4`), `C3` (`FDR=0.0236`), `C8B` (`FDR=0.0236`), `IGHV3-13` (`FDR=0.0246`). |
| `hla` | **Replicated null / bifurcation** (multi-ancestry) | Bonferroni `0.05 / n_alleles` (`META3`: `1.52e-4` across `330` alleles) | **`META3` (`MS 2,086/224,773`, `CFS 4,364/218,442`):** `24` Bonferroni-sig alleles for MS vs **`0`** for CFS (top CFS `H.01.04`, `OR=1.42`, `p=0.00317`). **`HLA-DRB1*15:01`:** MS `OR=2.70` (`p=9.76e-154`) vs CFS `OR=1.06` (`p=0.0736`), **diff `Z=+18.78`, `p=1.13e-78`**. Bifurcation holds in EUR (`Z=+18.11`, `p=2.73e-73`), AFR (`Z=+3.29`, `p=0.001`), and AMR (`Z=+3.77`, `p=1.64e-4`). **FinnGen R13 `G6_POSTVIRFAT`:** **`314` cases / `460,581` controls** (not `2,382`); `rs9462027` (`G→A`) `beta=-0.1865`, `SE=0.0895`, `p=0.0371`. |
| `wes` | **Discovery / requires external replication** | Exome-wide Bonferroni `0.05 / n_genes` (`2.63e-6` to `2.74e-6`) | **`CFS_20002_1482` `missense|LC` (`19,030` genes, `λ_GC=0.843`):** **`AFG3L2`** SKAT-O `p=6.928e-7` (`Burden p=1.138e-6`, `beta=+0.0374`) **[exome-sig]**; `ETFDH` `p=2.875e-2`. **`pLoF|missense|LC` (`18,259` genes, `λ_GC=0.833`):** `AFG3L2` `p=1.250e-6` **[exome-sig]**; `ETFDH` `p=5.755e-4`. **`pLoF`:** `PDK1` `p=1.255e-4`, `HPDL` `p=2.599e-4`, `ETFDH` `p=4.019e-3`, `AFG3L2` `p=1.000`. **Calibration nulls:** `synonymous` (`AFG3L2 p=0.090`, `ETFDH p=0.446`); **`G93_Brain_PVFS`** (`AFG3L2 p=0.073`, `ETFDH p=0.931`). |
| `sleep-sd` | **Exploratory** (post-hoc secondary comparison) | Nominal 95% CIs (200-block jackknife LDSC, `953,356` SNPs) | `r_g(DecodeME, Fibromyalgia) = +0.743 [+0.677, +0.810]` (`p=1.85e-106`). **DecodeME:** mean sleep `+2.04 min [+0.26, +3.82]` (`r_g=+0.111`, `p=0.0244`), nightly SD **`-0.14 min [-1.25, +0.97]`** (`p=0.801`). **Fibromyalgia:** mean `+0.24 [-1.24, +1.72]` (`p=0.754`), nightly SD **`+2.17 min [+1.28, +3.06]`** (`r_g=+0.423`, `p=1.99e-6`). **Shift-work calibration:** SD `+1.38 [+0.11, +2.66]`. **Excess nightly SD (FM − DecodeME):** **`+2.31 min [+1.09, +3.53]`**, `p=1.99e-4`. |
| `kmo-csf` | **Replicated locus dissociation; null for ME/CFS risk** | One-signal coloc posterior `H3` vs `H4` (500 kb, `MAF ≥ 0.03`) | **`rs12079041-A`:** CSF kynurenine `+0.067` (`p=1.32e-24`, Wang) and `+0.332` (`p=8.11e-6`, Reus), CSF quinolinate **`-0.168` (`p=1.08e-13`)**, CSF kynurenate `+0.051` (`p=0.00168`); CLSA plasma kynurenine `+0.039` (`p=0.16`) & quinolinate `-0.033` (`p=0.219`). **`rs61825638-T`:** CLSA plasma kynurenate `+0.336` (`p=1.41e-85`). **Coloc CSF quinolinate vs Reus CSF kynurenine (`2,632` SNPs):** `H4=0.983` (`scale=0.15, p12=1e-5`, opposing mass `1.000`), dropping to `H4=0.533` (`scale=0.05, p12=1e-5`) and `H4=0.103` (`scale=0.05, p12=1e-6`). **Coloc CSF vs CLSA plasma quinolinate (`2,916` SNPs):** **`H3=0.990–1.000`, `H4=0.000–0.004`**. **GTEx v10 `KMO`:** `rs12079041` → `Nerve_Tibial` (`NES=+1.23`, `p=4.7e-54`); `rs61825638` → `Whole_Blood` (`NES=-0.17`, `p=7.3e-7`), `Spleen` (`NES=-0.28`, `p=1e-6`). **DecodeME1 null:** `rs12079041-C` `OR=1.0019 [0.9584, 1.0474]` (`p=0.932`), `rs61825638-T` `OR=0.9975 [0.9692, 1.0267]` (`p=0.866`). |

## Honest limitations and cohort/LD caveats

- **`cic`**: `PXD065439` is a single-center IgG-pulldown proteomic dataset with complete batch confounding for batch `1380` (ME-only) and batch `1493` (MS-Control-only). `PCSCFS` appears only in batch `1481`, and `IGLV2-11` is driven by `PCSCFS`, **not** classic `MECFS`. Independent blinded replication with MS controls in the same batch is required before treating CIC hits as ME/CFS biomarkers.
- **`hla`**: Absence of HLA-DRB1*15:01 signal in All of Us EHR-coded `SS_807.1` rules out an MS-like major-effect DRB1*15:01 architecture at that power, not smaller HLA effects or pathogen-specific/post-infectious subtypes. FinnGen R13 `G6_POSTVIRFAT` has only `314` cases (`460,581` controls), so negative/weak lookups there carry wide standard errors.
- **`wes`**: Genebass rare-variant burden hits are **unreplicated** outside UK Biobank, `λ_GC` is deflated (`0.83–0.87`) reflecting binary case-control sparsity (`CFS_20002_1482` self-report), and `AFG3L2`/`ETFDH` do **not** replicate in ICD-10 `G93_Brain_PVFS`. Treat as exploratory gene-prioritization leads requiring independent sequencing cohorts and variant-level carrier inspection.
- **`sleep-sd`**: The DecodeME vs fibromyalgia split is a secondary comparison on summary statistics from different ascertainment designs (UK volunteer biobank vs coded clinical cohorts); participation and education genetics confound sleep variability, and genetic associations do not prove patient-level sleep phenotypes. Using a 5-trait covariance matrix yields minor (~0.05–0.10 min) differences relative to a 12-trait matrix.
- **`kmo-csf`**: One-signal colocalization (`H3/H4`) is sensitive to prior effect-size scale and `p12` (shown explicitly above), cannot separate tightly linked causal variants (`rs12079041` vs `rs12083705`, 157 bp apart), and does not establish causal tissue/cell type (GTEx v10 `Nerve_Tibial` is peripheral). Null DecodeME odds ratios weaken large lifelong additive susceptibility effects of these two alleles, not acquired or post-exertional CSF metabolic shifts.
