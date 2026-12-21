# Exploratory DecodeME Conditional Heritability Partition and Germline Null Checks

Standalone script running directly on public upstream GWAS summary statistics (`DecodeME`, comparator GWAS, `BaselineLD v2.2`) and Human Protein Atlas (`HPA`) expression tables.

*Methodological note:* The three-way conditional LDSC partition below is an exploratory conditional decomposition of common-variant heritability and should be treated as hypothesis-generating pending independent peer review and replication. Likewise, resting bulk NK-cell RNA-seq (`TRPM3`) checks baseline mRNA abundance and germline GWAS association; it does not directly test patch-clamp ion-channel electrophysiology.

## Public Data Sources

- **DecodeME GWAS summary statistics:** Boutin, Bretherick, Devereux-Cooke, Ponting et al., *medRxiv* (2025), DOI [`10.1101/2025.08.06.25333109`](https://doi.org/10.1101/2025.08.06.25333109) ([OSF deposit](https://osf.io/rgqs3/files/osfstorage); `gwas_1.regenie.gz`, `gwas_qced.var.gz`).
- **Human Protein Atlas (HPA) Monaco immune RNA-seq:** [`rna_immune_cell_monaco.tsv.zip`](https://www.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip) (auto-downloaded).
- **Human brain snRNA-seq:** Siletti et al., *Science* (2023), via HPA [`rna_single_nuclei_cell_type.tsv.zip`](https://www.proteinatlas.org/download/tsv/rna_single_nuclei_cell_type.tsv.zip) (auto-downloaded for lineage checks).
- **Comparator GWAS & LD scores (optional full partition):** Fibromyalgia without UK Biobank (`Kerrebijn et al.`, *Nat Med* 2026, `EUR_no_UKB.tsv.gz`), Depression (`FinnGen` R13, `finngen_R13_F5_DEPRESSIO.gz`), College Education (`Neale UKB 6138_1`), BMI (`Locke et al.`, *Nature* 2015, `GCST002783`), and European `BaselineLD v2.2` LD scores.

## Key Reproduced Results

- **`TRPM3` baseline RNA & germline check:** In HPA Monaco bulk FACS NK-cell RNA-seq (`14,734 / 20,162` genes detected at `TPM > 0`, `NKG7 = 3,062.9 nTPM`), `TRPM3` measures **`0.0 nTPM`** (`TPM = 0.0`, `pTPM = 0.1`). Across all `3,249` QCed `DecodeME` SNPs spanning the `TRPM3` gene body, there are **`0` Bonferroni hits** (`lead p = 0.00229`, `p_Bonf = 1.000`). (This checks resting bulk transcript level and common germline variation, not low-copy ion-channel patch-clamp electrophysiology.)
- **`IDO2` & `MTHFR` germline checks:** All four canonical coding variants (`IDO2` `R248W` `rs10109853`, `Y359X` `rs4503083`; `MTHFR` `C677T` `rs1801133`, `A1298C` `rs1801131`) are TOST-equivalent to null (`OR = 0.992–1.012`, `p = 0.389–0.821`). Exact logistic score bounds exclude recessive `IDO2 R248W T/T` `OR > 1.055`, repulsion-LD biallelic/compound-het `IDO2` `OR > 1.069`, and recessive/biallelic `MTHFR` `OR > 1.105–1.117`.
- **Exploratory 3-way LDSC partition (`M = 1,011,121` non-MHC HapMap3 SNPs):** **`56.1%`** shared with fibromyalgia + depression, **`11.4%`** volunteer ascertainment (`Edu + BMI | FM + Dep`, `p = 5.24e-05`), and **`32.5%`** residual ME-unique common-variant heritability (`Z_jk = 4.73`), led by **`UNC13C`** (`Z_Unique = +5.73`), **`BTN3A2`** (`+4.77`), **`H4C6`** (`+4.59`), and **`CA10`** (`+3.99`).
- **Brain cell-lineage convergence (earlier exploratory check, superseded by full multi-atlas `MAGMA v1.10` below):** In Siletti (2023) 13-lineage 2-Mb cluster-robust paired difference tests (`ME_Unique - Shared`), `Astrocytes_Only` initially led (`t_diff = +3.49`, `BH-FDR = 0.0066` on HM3 SNPs; HPA 4-trait regional panel `BH-FDR = 0.105`). As shown in the follow-up multi-atlas `MAGMA v1.10` audit below, unsigned statistics on SNP-level residual GWASs suffer severe mirror-image contamination, and under mirror-free gene-level conditioning astrocytes collapse to null (`P = 0.154–0.264`).

## Follow-Up Multi-Atlas CNS Localization & OpenTargets v4 Druggability Audit (`384` `MAGMA v1.10` Runs)

Extending the partition above with exact multivariate `GenomicSEM::ldsc` (using full LDSC intercept covariance matrices across DecodeME GWAS-1, DecodeME+MVP `CFS2`, infectious-onset `MEinf`, Fibromyalgia 2026, Howard MDD, Okbay `EA4`, and UKB participation) and `384/384` real `MAGMA v1.10` runs across **GTEx v10 (54 tissues / 13 brain regions)**, **Siletti et al. (*Science* 2023, 3.3M human brain nuclei, 31 superclusters / 461 clusters)**, **human HYPOMAP (433k hypothalamic nuclei, C1–C3)**, and live **OpenTargets GraphQL v4** establishes four sharper conclusions:

1. **Exact `GenomicSEM` ME/CFS-specific heritability:** Subtracting `FM + MDD + EA4` removes **`67.7%`** of DecodeME GWAS-1 `h²` (`FM std_β = +0.840, P = 4.8e-24`; `MDD +0.078, P = 0.22`; `EA4 +0.330, P = 5.1e-16`), leaving **`32.3% ± 6.7%`** ME/CFS-specific heritability (`h²_obs = 0.0751 ± 0.0126`, **`h²_Z = 5.98`**, `λ_GC = 1.036`, LDSC intercept `0.990`, residual `r_g` with FM `+0.017`, MDD `-0.001`, EA4 `+0.012`, `0` GWS SNPs). Across secondary cohorts, **`CFS2` (`DecodeME+MVP`) retains `36.1% ± 6.6%` (`h²_Z = 6.30`)** and **`MEinf` retains `37.5% ± 8.2%` (`h²_Z = 5.36`)**. Adding UKB questionnaire/biobank participation (`PART_MHQ + PART_UKB`) absorbs the entire `EA4` excess (`std_β 0.330 → 0.091, P = 0.41`), confirming DecodeME's positive `EA4` component reflects volunteer ascertainment bias and leaving **`26.7% ± 6.8%` (`h²_Z = 5.09`)**.
2. **Brain cell-type localization (SNP-level residual null vs. mirror-free conditional MAGMA):**
   - **Strict SNP-level residual GWAS (`DecodeME_minus_FM_MDD_EA`, `CFS2_minus_FM_MDD_EA`, `MEinf_minus_FM_MDD_EA`):** **`0`** tissues or brain cell types pass `BH-FDR < 0.05` in any atlas (`0/54` GTEx v10, `0/13` GTEx brain, `0/31` Siletti superclusters, `0/461` Siletti clusters, `0/13–156` HYPOMAP), because removing 68% of `h²` collapses gene-level MAGMA power AND **unsigned MAGMA statistics on residual GWASs retain severe mirror-image contamination** (`r = +0.402` with FM and `+0.363` with EA4 across 461 clusters despite `r_g ≈ 0.01`).
   - **Mirror-free conditional `MAGMA --gene-covar` (`AvgExpr + PanNeuron + Z_FM + Z_DEP + Z_EA4`):** **EXACTLY ONE brain cell class in the 3.3M-cell Siletti atlas survives `BH-FDR < 0.05`:** **Striatal `Eccentric medium spiny neurons` (`EMSN`)** (`ME_all`: `Z = 3.11, P = 9.43e-4, FDR = 0.0292`; `CFS2_META`: **`Z = 3.65, P = 1.30e-4, FDR = 0.0040`**), ranking **`EMSN > D1 MSN > D2 MSN`** (`D1 MSN` is *negative* in depression `DEP medZ = -0.66`), and completely **absent from Fibromyalgia (`P = 0.201`), MDD (`P = 0.446`), and EA4 (`P = 0.0805`)** once pan-neuronal specificity is conditioned out. *(Caveat: errors-in-variables under-correction makes `EMSN` ME/CFS's leading specific neuronal preference rather than a proven "ME/CFS-only" cell type.)*
3. **Decisive 5-way CNS circuit falsifications:** Common-variant ME/CFS heritability (raw and conditioned) is null or negative in:
   - **Hypothalamic PVN neuroendocrine & orexin neurons** (`CRH`/`OXT`/`AVP`/`HCRT`: `C1a_PVN_CRH_OXT_AVP_OREXIN P = 0.666`; `C1_HYPO_AUTONOMIC P = 0.301`; Siletti `410:Splat_410` resid `Z = -0.05`; HYPOMAP C3 `AVP/OXT/CRH/POMC/HDC` all `Z ∈ [-0.82, +0.74]`; HYPOMAP's lone hit `C1-5 Pre-1` correlates `r = 0.753` with Siletti `MSN` / `0.711` with `EMSN`).
   - **Brainstem monoaminergic & vagal autonomic nuclei** (`LC` norepinephrine `Z = -1.88, -1.58`; `DRN` serotonin `Z = -0.21, +0.01`; `NTS/DMV` vagal `Z = +0.05`; `PAG/Reticular` `ME_all medZ = -0.67`, resid `-1.45`; `C4_BRAINSTEM_VAGAL_NTS_PAG P = 0.214`).
   - **BBB / Neurovascular / Glia** (`Vascular P = 0.838`, `Choroid plexus P = 0.743`, `Microglia P = 0.409`, `Oligodendrocyte P = 0.801`, `Astrocyte condZ P = 0.154–0.264`, `C3_BBB_NEUROVASC P = 0.381`).
   - **Cortical `VIP` & `SST` interneurons** (collapse from `+0.59 / +0.82` to `-0.34 / -1.15` — 100% shared MDD/FM/SCZ).
4. **Gene-level collapse & OpenTargets v4 druggability audit:**
   - **Prior leads collapsing under `FM + MDD + EA4` subtraction:** **`EPHB1`** (`Z_ME = 3.70, Z_CFS2 = 4.75 → Z_RES = +0.02`; NAcc SuSiE eQTL `rs36182` and CSF pQTL `rs4955461` collapse to `Z_RES = +0.51`), **`NT5C2`** (`3.12 → -0.09`), **`CNNM2`** (`2.99 → -0.47`), **`RERE`** (`3.44 → -0.49`), **`RABGAP1L`** (`3.09 → +0.63`), **`OLFM4`** (`2.55 → +0.31`), **`DRD2`** (`2.50 → -0.56`), **`GRIA1`** (`3.35 → +1.37`), and **`HTT`** (`3.06 → +1.09`, SingleBrain `H4_fm = 0.9999`). Unsigned residual `NOBOX` (`FDR = 0.0406`) is exposed as a non-brain (`0.00 CPM`) oocyte TF artifact inflated by opposite-sign `Z_EA4 = -3.06`.
   - **`0 / 16` genuine ME/CFS-specific CNS genes have an approved or Phase 2/3 CNS-penetrant drug in OpenTargets v4** (`LRRC7`, `UGP2`, `ATAD3B`, `PLCL1`, `ZNF536`, `COG5/GPR22`, `ARFGEF2/CSE1L/STAU1`, `TAOK3/PEBP1`, `NRXN1`, `NLGN1`, `CA10`; `CACNA1E`'s gabapentinoid entry is a 26-subunit complex annotation trap since gabapentinoids bind α2δ `CACNA2D1/2`, not Cav2.3 pore `CACNA1E`).
   - **Sole tractable *de novo* ME/CFS-specific CNS discovery lead:** Brain-specific orphan Class A GPCR **`GPR22`** (`chr7q22.3`, `Z_ME = 3.46, Z_CFS2 = 3.57, Z_FM = 0.26`, SingleBrain inhibitory-neuron sc-eQTL **`H4_cfs = 0.779, H4_fm = 0.004, H4_spec = 0.604`**, **`risk ↑ GPR22`** → future antagonist discovery, `0` clinical compounds; **pending dedicated fine-mapping to separate `GPR22` from neighboring `COG5`/`HBP1` on chr7q22.3**).

## Usage

```bash
# Fast mode (HPA Monaco auto-downloaded + DecodeME TRPM3/IDO2/MTHFR/lead loci):
python reproduce.py --decodeme-dir /path/to/decodeme

# Full raw-GWAS mode (adds 3-way LDSC partition + Siletti 13-lineage test):
python reproduce.py --decodeme-dir /path/to/decodeme --ldsc-dir /path/to/baselineLD \
  --fm-file EUR_no_UKB.tsv.gz --dep-file finngen_R13_F5_DEPRESSIO.gz \
  --edu-file ukb_6138_1_college_edu.tsv.bgz --bmi-file BMI_GIANT_GCST002783.h.tsv.gz \
  --genes-file gencode.v47.basic.annotation.gtf.gz
```
