# Neuronal Open-Chromatin Heritability, 757-Brain Single-Nucleus eQTL Colocalisations, and Clean Non-Replications

Standalone **Tier A (100% public data)** reproduction suite for five genetic architecture, brain-regulatory, and non-replication checks across ME/CFS and comparator traits. No controlled-access matrices, participant identifiers, or hardcoded result tables are included; missing public inputs exit cleanly with code `2` and upstream URLs.

## Quick start

```bash
# Run all five checks against local public data (with live FinnGen R13 remote tabix/API):
python reproduce.py --check all \
  --data-dir /path/to/public_genetics_dir \
  --baseline-dir /path/to/baselineLD_v2.2 \
  --wld-dir /path/to/weights_hm3_no_hla \
  --western-csf-xlsx /path/to/western2024_MOESM4.xlsx \
  --mvp-cfs-file /path/to/GCST90479178.tsv.gz \
  --decodeme-file /path/to/decodeme_gwas_1.parquet \
  --live-finngen \
  --magma-bin /path/to/magma

# Run individual checks:
python reproduce.py --check partition --data-dir /path/to/public_genetics_dir --baseline-dir /path/to/baselineLD_v2.2 --wld-dir /path/to/weights_hm3_no_hla
python reproduce.py --check eqtl --data-dir /path/to/public_genetics_dir --western-csf-xlsx /path/to/western2024_MOESM4.xlsx
python reproduce.py --check afg3l2 --mvp-cfs-file /path/to/GCST90479178.tsv.gz --live-finngen
python reproduce.py --check foxp4 --decodeme-file /path/to/decodeme_gwas_1.parquet --mvp-cfs-file /path/to/GCST90479178.tsv.gz --live-finngen
python reproduce.py --check hpo --data-dir /path/to/public_genetics_dir --magma-bin /path/to/magma
```

## Public upstream data sources

- **DecodeME GWAS:** Boutin, Bretherick, Devereux-Cooke, Ponting et al., *medRxiv* (2025), DOI [`10.1101/2025.08.06.25333109`](https://doi.org/10.1101/2025.08.06.25333109) ([OSF `rgqs3`](https://osf.io/rgqs3/)).
- **US Veterans (MVP) CFS GWAS:** GWAS Catalog [`GCST90479178`](https://www.ebi.ac.uk/gwas/studies/GCST90479178) (`3,891` cases / `439,202` controls).
- **FinnGen R13 Summary Statistics & REST API:** [`G6_POSTVIRFAT`](https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_G6_POSTVIRFAT.gz) (`314` cases / `460,581` controls), `M13_FIBROMYALGIA` (`4,005` cases), and autoimmune positive controls (`G6_MS`, `M13_RHEUMA`, `L12_PSORIASIS`) via [FinnGen R13 public release](https://www.finngen.fi/en/access_results) (live remote BGZF/tabix + REST lookup supported via `--live-finngen`).
- **CATlas Human Brain & Body snATAC-seq Open Chromatin:** Li et al., *Science* (2023), DOI [`10.1126/science.adf7044`](https://doi.org/10.1126/science.adf7044); Zhang et al., *Cell* (2021), DOI [`10.1016/j.cell.2021.10.024`](https://doi.org/10.1016/j.cell.2021.10.024) ([CATlas v1 downloads](https://decoder-genetics.wustl.edu/catlasv1/catlas_downloads)).
- **BaselineLD v2.2 & 1000G EUR LD Weights:** Alkes Price Lab [`LDSCORE`](https://alkesgroup.broadinstitute.org/LDSCORE/).
- **SingleBrain 757-Donor Brain sn-eQTL Meta-Analysis:** Raj Lab, Zenodo [`14908182`](https://doi.org/10.5281/zenodo.14908182) (`983` samples / `757` donors across `7` major brain cell types: `Ext`, `IN`, `Ast`, `OD`, `OPC`, `MG`, `End`).
- **Western et al. (2024) CSF pQTLs:** *Nature Genetics* (2024), DOI [`10.1038/s41588-024-01972-8`](https://doi.org/10.1038/s41588-024-01972-8) (Supplementary Table 2, `MOESM4`, SomaScan 7k, `n ≈ 3,400`).
- **Long COVID `FOXP4` Lead Variant Comparator:** Lammi et al., *Nature Genetics* (2025), DOI [`10.1038/s41588-025-02100-w`](https://doi.org/10.1038/s41588-025-02100-w) (`rs9367106-C`).
- **Human Phenotype Ontology (HPO) & MAGMA:** [`phenotype_to_genes.txt`](https://purl.obolibrary.org/obo/hp/hpoa/phenotype_to_genes.txt); MAGMA v1.10 (de Leeuw et al., *PLoS Comput Biol* 2015, [`cncr.nl/research/magma`](https://cncr.nl/research/magma/)).
- **Open Targets Platform (optional druggability check):** [Open Targets](https://platform.opentargets.org/) drug mechanism-of-action and molecule tables.

## Sub-checks, status, and reproduced public results

| Sub-check | Status | Significance / calling rule | Key reproduced findings |
|---|---|---|---|
| `partition` | **Exploratory** (not proven ME-specific after full subtraction) | 200-block jackknife sLDSC (`1,171,255` non-MHC HM3 SNPs) on top of `baselineLD v2.2` | **ME/CFS meta (`DecodeME + veterans`):** `NEURON` enrichment **`3.46 ± 1.06`** (`coef_z = +2.20`) vs `IMMUNE` **`-0.35 ± 1.22`** (`coef_z = -0.84`), `GLIA` `1.83 ± 1.68`, `BODY_OTHER` `0.46 ± 0.75` (`DecodeME` alone: `NEURON 4.06 ± 1.07`, `IMMUNE 0.41 ± 1.18`). **Autoimmune positive controls (FinnGen R13):** strong `IMMUNE` enrichment in MS (`8.69 ± 2.86`), RA (`8.85 ± 1.82`, `z = +3.94`), and psoriasis (`8.16 ± 1.64`, `z = +3.11`). **Critical subtraction & participation caveat:** subtracting depression, pain, neuroticism, education, BMI, and participation attenuates `DecodeME` `NEURON` enrichment to **`2.67 ± 1.55`** (`coef_z = +0.40`, NS; `-0.30 ± 2.75` after also subtracting fibromyalgia), while `UK Biobank participation` itself shows `NEURON` **`4.23 ± 0.59`** (`z = +3.27`) and `MHQ participation` **`4.38 ± 0.63`** (`z = +4.80`). |
| `eqtl` | **Exploratory** (small per-allele ORs; zero druggable ME-specific target) | Wakefield ABF `PP.H4 >= 0.8` (non-MHC; `p1=p2=1e-4, p12=1e-5`); BH-FDR `< 0.05` across `1,054` CSF cis-pQTLs | **`14` genes across `7` loci** colocalise at `PP.H4 >= 0.8`. **`STAU1`** (`Ext`, `rs2024959`): `H4 = 0.920` (`DecodeME 0.925`, `FM 0.271`, `spec 0.337`; risk allele lowers expression `-0.229`, per-allele `OR = 1.073`). **`UGP2`** (`Ext/Ast/IN`): `H4 = 0.985 / 0.983 / 0.978` (`DecodeME 0.974–0.979`, `FM 0.005–0.011`, `spec 0.872–0.973`; risk allele lowers expression `-0.29 / -0.20 / -0.24`, per-allele `OR = 1.073–1.076`; GWAS lead `rs6546029` meta `OR = 1.0735`, `p = 4.62e-7`, `DecodeME 1.074`, `MVP 1.071`, `FM 0.996`). **Neuron vs non-neuron call rate:** `15/581 (2.58%)` vs `11/746 (1.47%)`, **`OR = 1.77`, Fisher `p = 0.165` (NS)**. **Druggability:** `0` druggable ME-specific targets (`HTT` is the sole drug-annotated gene, Phase 3 ASO `TOMINERSEN`, with `H4_fm = 1.000`, `H4_spec = 0.005`). **Western 2024 CSF cis-pQTLs (`1,054` aptamers):** single proteome-wide lead-variant hit **`EPHB1`** (`rs4955461`, `z_cfs = +5.08`, `p = 3.74e-7`, `BH-FDR = 3.95e-4`, per-allele `OR = 1.059`, `DecodeME z = +4.04`, `MVP z = +3.22`, `FM z = +3.29`, `spec z = +1.96, p = 0.050`). |
| `afg3l2` | **Clean non-replication** (downgrades UKB Genebass discovery) | Pre-specified one-sided risk test (effect allele `A`, `AFG3L2 p.Leu772Phe`, `rs117182113`) | Absent from `DecodeME` (`MAF >= 1%` filter; `0 / 8,902,782` variants `< 0.5%`). **US veterans MVP CFS (`3,891` cases, `r² = 1.002`):** `OR = 0.968 [0.650, 1.441]`, two-sided `p = 0.873`, one-sided `p = 0.564`. **FinnGen R13 PVFS (`G6_POSTVIRFAT`, `314` cases):** `OR = 0.720 [0.144, 3.598]`, two-sided `p = 0.689`, one-sided `p = 0.656`. **Combined independent non-UKB (`4,205` cases):** **`OR = 0.952 [0.647, 1.400]`**, two-sided `p = 0.802`, **one-sided `p = 0.599` (NOT replicated)** — points to winner's curse in UKB self-report WES (see [`../immune-complexes-and-genetics/`](../immune-complexes-and-genetics/)). Secondary comparator (not in test): FinnGen R13 fibromyalgia (`4,005` cases) `OR = 1.394 [0.882, 2.204]`, `p = 0.155`. |
| `foxp4` | **Clean null** (no replication of Long COVID lead locus) | Two-sided Wald test (allele `C`, Long COVID risk allele) | **`FOXP4 rs9367106-C`:** `DecodeME` (`15,579` cases) `OR = 0.972 [0.877, 1.077]`, `p = 0.585`; `US veterans MVP CFS` (`3,891` cases) `OR = 0.911 [0.758, 1.094]`, `p = 0.318`; **Combined ME/CFS (`DecodeME + MVP`):** **`OR = 0.957 [0.875, 1.047]`, `p = 0.335`** (null, opposite sign to Long COVID risk). Comparators: Fibromyalgia `OR = 0.999` (`p = 0.951`), FinnGen R13 PVFS (`314` cases) `OR = 1.198` (`p = 0.256`). |
| `hpo` | **Clean null** (`0` clinically coherent Mendelian term hits) | Competitive one-sided MAGMA `BH-FDR < 0.05` across `4,067` HPO terms (`15–600` genes) | **Positive controls calibrate cleanly:** `SCZ` (`16` FDR hits), `BMI` (`11`), multisite chronic pain `MCP` (`9`), `EA` (`4`), `TIRED` (`1`). **ME/CFS traits:** `0` FDR hits in `ME_all`, `CFS2_SPEC`, `ME_inf`, and `ME_noninf`; `1` biologically incoherent hit in `CFS2_META` (`HP:0000048 Bifid scrotum`, `p = 1.08e-5`, `FDR = 0.0438`) -> **`0` clinically coherent hits**. **Pre-specified focal terms (`CFS2_META`):** `Exercise intolerance` `p = 0.088`, `Myalgia` `p = 0.078`, `Migraine` `p = 0.084`, `Fatigue` `p = 0.229`, `Abnormality of mitochondrial metabolism` `p = 0.298`, `Autoimmunity` `p = 0.432`, `Immunodeficiency` `p = 0.565`, `Orthostatic hypotension` `p = 0.730`, `Joint hypermobility` `p = 0.871`. |

## Honest limitations and scope caveats

- **Small per-allele effect sizes (`OR ≈ 1.06–1.08`):** Even the cleanest colocalised loci (`STAU1`, `UGP2`, and the lead-variant CSF pQTL `EPHB1`) carry very small common-variant per-allele odds ratios (`1.059–1.076`) and have **zero druggable ME-specific targets** in Open Targets (`HTT` is shared with fibromyalgia at `H4_fm = 1.000`, `H4_spec = 0.005`).
- **Neuronal open-chromatin enrichment is not proven ME-specific:** While unadjusted ME/CFS heritability sits in neuronal rather than immune open chromatin (`3.46 ± 1.06` vs `-0.35 ± 1.22`, sharply contrasting with MS/RA/psoriasis at `8.2–8.8×`), subtracting correlated psychiatric, pain, educational, and volunteer-participation genetics attenuates the signal to `2.67 ± 1.55` (`coef_z = +0.40`, NS), and `UK Biobank participation` itself exhibits `4.23 ± 0.59` neuronal enrichment. Likewise, SingleBrain sn-eQTL colocalisations show no statistically significant enrichment of neurons over non-neuronal brain cell types (`OR = 1.77`, `p = 0.165`).
- **`EPHB1` is a lead-variant CSF pQTL lookup, not a full colocalisation:** Full CSF SomaScan summary statistics from Western et al. (2024) are not public; only index cis-pQTL variants are available in Supplementary Table 2, so `EPHB1` (`rs4955461`) requires formal colocalisation once full CSF summary statistics are released, and also shows signal in fibromyalgia (`z = +3.29`, `p = 0.0010`).
- **Rare-variant & Mendelian power limits:** The `AFG3L2 p.Leu772Phe` non-replication (`OR = 0.95 [0.65–1.40]`) rules out the large UKB discovery effect (`OR ≈ 2.4`), not ultra-rare private variants in other genes; similarly, the `4,067`-term HPO MAGMA scan tests common-variant enrichment across Mendelian disease gene sets, not rare monogenic phenocopies in individual patients.
