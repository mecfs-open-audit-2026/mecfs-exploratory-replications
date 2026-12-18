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
- **Brain cell-lineage convergence (hypothesis-generating):** In Siletti (2023) 13-lineage 2-Mb cluster-robust paired difference tests (`ME_Unique - Shared`), **`Astrocytes_Only`** is the leading `ME_Unique > Shared` lineage (`t_diff = +3.49`, `BH-FDR = 0.0066` on HM3 SNPs; `BH-FDR = 0.0185` on the full `7.94M` genome-wide overlap). On the HPA 4-trait regional panel, astrocyte enrichment sits at `BH-FDR = 0.105`.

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
