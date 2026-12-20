# Exploratory Cross-Cohort ME/CFS Analyses, Perturbation Checks, and Negative Controls

Standalone Python scripts testing where ME/CFS biology actually holds up — across genetics, skeletal muscle biopsies, randomized human interventions, post-exertion dynamics, cerebrospinal fluid, proteomics, metabolomics, microbiome, and clinical-trial engineering.

*Scope & transparency note:* These analyses originated from an AI-assisted systematic audit across public and authorized ME/CFS datasets. Observational analyses are **hypothesis-generating and confound-filtering**, not causal proofs or cures. Pure published-paper forensic audits are kept in a separate 100%-public repo ([`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026)). No controlled-access files or participant identifiers are redistributed here.

---

## Empirical Modules (Ordered by Scientific Importance)

| # | Module | Access | Plain-English Takeaway (Computed Directly From Raw / Upstream Files) |
|---:|---|---|---|
| 1 | [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/) | **Public** | **Building on DecodeME's CNS/neuronal heritability finding, inherited ME/CFS risk shows zero/negative resting (`-0.49×`) and stimulated (`-7.32×` / `-1.16×`) peripheral immune open-chromatin enrichment (vs `10–46×` in MS/RA/psoriasis) and no ME-specific classical HLA signal.** Also refutes Norwegian `HLA-C*07:04` (`OR 1.04` vs `2.1`), flags DecodeME `DQA1*05:01` as a separate-typing missingness artifact (`5.1%` vs `1.0%`), shows `HEAL2` is generic neuronal overlap (`p = 0.084`), rules out `AFG3L2` (`OR 0.95`), `FOXP4` (`OR 0.96`), and `4,067` Mendelian terms (subject to cross-cohort ascertainment differences), and maps brain sn-eQTLs (`STAU1`, `UGP2`, CSF `EPHB1`) with zero druggable ME-specific target yet. |
| 2 | [`muscle-biopsy-vs-bedrest/`](muscle-biopsy-vs-bedrest/) | **Public** | **Calibrating Charlton & Wüst (2026) and Appelman et al. (2024) skeletal muscle biopsies quantitatively against 60-day AGBRESA bed rest: ME/CFS loses `32%` capillary density relative to bed rest, replicating in both sexes (`-33.1%` F, `-30.2%` M).** Survives fiber-size and `%Type I` adjustment (`-13.0%, p = 0.043`). In Appelman Long COVID PEM+ biopsies: lower `HPLA`/`Citrate`/Complex II/ETS, `+268%` muscle amyloid, selective `GSR`/`NQO1` drop (opposite to bed rest), and Day-7 joint thiol depletion (`-0.91 SD`; individual `FDR > 0.12`). `MT-13` drops in both disease and 20d bed rest. |
| 3 | [`randomized-human-perturbations/`](randomized-human-perturbations/) | **Public** | **Human intervention trials narrow mechanisms far better than resting blood snapshots.** Acute sleep loss flips Berlin's thalamic MRI hyperconnectivity (`-0.036`, `-0.047`); clearing GPCR autoantibodies leaves `9/9` saline-arm patients severely fatigued (`FSS ≥ 5.67/7`); `RituxME` variance (`SD 1.04` vs `1.59`) and washout covariance rule out large cancelling hidden responders; Siltuximab IL-6 blockade shifts Bergen's `HRG`/`CD27`/`MAP2K4` pattern; and 6 CKD HIF-PHI (`N = 9,343`) + `EFFECT-KTx` IV iron trials show null fatigue gains despite Hb/ferritin rises. |
| 4 | [`dynamic-cpet-and-csf/`](dynamic-cpet-and-csf/) | **mapMECFS / NIH** | **Signals that actually show up after exertion or in spinal fluid — plus a major SomaScan dilution warning.** Reproduces 24h post-CPET slow-twitch `MYBPC1` (`p = 3.7e-5`, 5/5 sex/site), `~24.5h` lactate-matched `Fumarate` (`p = 1.5e-3`), exploratory `72h` PBMC Seahorse drop (`p = 0.045`), and drug-free HPLC CSF catecholamine depletion (`MHPG -11.9%`, `DHPG -23.2%`, `FDR = 0.040`). Also flags Cornell SomaScan dual-dilution drift (`95.8%` Renin, `73.6%` EPO, `>50%` variance in `2,403/6,406` probes on both days). |
| 5 | [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | **Public** | **Decomposes `DecodeME` into shared fibromyalgia/depression (`56%`), volunteer ascertainment (`11%`), and residual ME-specific signal (`33%`), while ruling out `IDO2`/`MTHFR`/`TRPM3` germline/bulk-RNA claims.** Notes exploratory `Astrocytes_Only` divergence (`FDR = 0.0066`) and clarifies `TRPM3` resting bulk NK RNA (`0.0 nTPM`) does not test patch-clamp channel electrophysiology. |
| 6 | [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | **mapMECFS + Public** | **Separates activity-orthogonal `MMP9`/`ANGPT2` from disuse (`COMP`/`CKM`/`MYL3`), rules out accelerated organ aging (`0/9` clocks), and resolves female hepcidin (`HAMP`) as *acquired pre-menopausal non-anemic iron depletion (NAID)* — NOT a universal/causal ME/CFS mechanism.** `FSH`-Low pre-menopausal women (`78/51`) drive 100% of the signal (`-0.740 SD, p = 2.2e-5, I² = 0%`; full NAID triad `FTH1 -0.632, EPO +0.454, sTfR/FTH1 +0.601`, NIH `<45y` `TSAT 16% vs 49%`), while `FSH`-High post-menopausal women (`54/35`) collapse to null (`IPD -0.112, p = 0.530`; `Case × FSH_High +0.798, p = 0.0048`) and males are opposite (`3×` higher ferritin). Stays strong in strictly 3-class drug-free women (`-1.068 SD, p = 0.0087`), but **core-iron MR (`TMPRSS6/HFE/SLC40A1/TFR2/DUOX2`) is 100% null (`p = 0.906`; exposing a naive 33-SNP Egger pleiotropy trap `p = 0.0097`)** and **Zurich 6M Long COVID women are opposite (`HAMP +0.607 SD, MWU p = 0.007`)**. |
| 7 | [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | **mapMECFS + Public** | **Replicates higher *R. gnavus* (`4/4` cohorts, `p = 8e-8`) and lower indolelactate (`6/6`, `q = 0.0007`), and splits dynamic post-CPET `ImP` from trait-stable `ImL`.** Imidazole propionate (`ImP`) shifts repeatably `~24.5h` after exertion (`93.8%`, PPI-free oral-gut link), whereas imidazole lactate (`ImL`) stays trait-stable (`24h ICC = 0.92`, `2-yr ICC = 0.85`). |
| 8 | [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | **mapMECFS + Public** | **Shows no detectable average resting bulk-plasma shift across 8 popular theories and exposes major medication/platelet confounds.** Formal TOST equivalence (`|d| < 0.25 SD`) holds for SSRI-free serotonin (`p = 0.013`; SSRIs drop serotonin `68–91%` and platelets explain `23%` of variance), `29/69` soluble coagulation proteins (`0/69` FDR), basal `TPSAB1`, resting cortisol/DHEA-S, and out-of-sample `6-AA`; other resting-blood panels (mold/CIRS, LPS/gut-barrier, bradykinin) show no average bulk-plasma elevation at rest (without testing microscopy microclots or exertional/local-tissue mechanisms). |
| 9 | [`immune-complexes-and-genetics/`](immune-complexes-and-genetics/) | **Public** | **Unmined circulating immune complexes (`FCN3` `FDR = 0.0025`, post-COVID `IGLV2-11` `FDR = 5e-7`), `All of Us` HLA-vs-MS split (`p = 1.1e-78`), sleep-variability divergence from fibromyalgia (`+2.31 min`), and `KMO` CSF-vs-blood dissociation (`DecodeME` MR null).** *Note:* UKB WES `AFG3L2` (`p = 6.9e-7`) failed independent replication (`OR = 0.95`, see module `#1`). |
| 10 | [`trial-and-wearable-engineering/`](trial-and-wearable-engineering/) | **Public** | **Practical clinical-trial and drug-safety engineering.** `28-day log(Steps)` gives `2.66×` trial efficiency over `7-day` raw steps (Fitbit overcounts SenseWear by `+982 steps/d`); Karvonen `50% HRR` pacing overshoots in chronotropic incompetence (`100%` vs `0%` Workwell `RHR+15`); `0/33,608` LINCS drugs overcome cross-tissue antagonism (`ρ = -0.41`); live OpenFDA FAERS (`21M` reports) flags midodrine/fludrocortisone supine HTN and IV FCM hypophosphatemia. |

### Conceptual Mathematical Appendix (No Human Data Fitted)

| Appendix | Module | Access | Scope |
|---|---|---|---|
| **A1** | [`pem-bistability-theory/`](pem-bistability-theory/) | **Public (Self-Contained)** | **Toy ODE / BVP mathematical appendix — zero human data fitted.** Shows conceptually how periodic daily load can create bistability even when full rest has a unique healthy equilibrium (`RK4` vs `solve_bvp` agreement `3.3e-10`; calibration-free convexity identity). *Abstract model units only — no empirical mapping to daily steps or human clinical scores.* |

---

## Notable Signals Tested and Downgraded (Not Promoted Here)

Cross-cohort stress-testing killed several initially attractive leads, kept here explicitly so others don't waste time on them:
- **`WASF3` / `XBP1s` 26-nt ER-stress / Complex IV muscle hypothesis (Wang & Hwang *PNAS* 2023):** Direct raw-read quantification of unconventional 26-nt `XBP1s` splicing across `179` SRA libraries (`12.77B` read mates) is *lower* in NIH PI-ME/CFS muscle (`2.51%` vs `3.66%`, `OR = 0.68`, `p = 0.58`) and null across matched NIH PBMCs, ONT Iso-Seq (`GSE350411`), and paired 24h/48h post-CPET PEM blood (`GSE128078`). `WASF3` tracks fast Type II fiber fraction (`type1_frac rho = -0.637, p = 0.00062`), collapsing to `+0.035 (p = 0.825)` after fiber-type adjustment in NIH muscle and `+0.006 (p = 0.990)` in Charité Long COVID muscle (despite `+2.77 log2FC` `HSPA5`), while NIH ME/CFS muscle `HSPA5` is significantly *down* (`p = 0.0027` after steps).
- **`GSE336805` mtDNA / PKR / ISR + ISRIB mouse signature:** Internally, `GSE336805`'s own `ISRIB vs DMSO` lung RNA-seq matrix (`n = 8 vs 8`) has **`0/21,544`** BH-FDR hits (`min q = 0.204`) and zero transcriptome-wide reversal of the post-viral signature (`rho = -0.007, p = 0.40`). Projected onto human cohorts, every ISR/ISRIB module sits at dead zero (`I² = 0%`, `p = 0.35–0.98`) across `4/4` established ME/CFS cohorts + 24h/48h post-CPET PEM (diverging from Charité Long COVID muscle, which shows macrophage/dsRNA-IFN myopathy and `BECN1`/`ULK1`/`TFEB` autophagy suppression).
- **SomaScan `CD27` (`seq.5412.53`) aptamer cross-reactivity warning:** In China Kadoorie Biobank paired plasma (`n = 3,976`), `5412-53` correlates **`+0.920`** with SomaScan `HRG` (`4996-66`), **`+0.412`** (rank `1/2,168`) with antibody-based Olink `HRG`, and only **`+0.025`** with antibody Olink `CD27` (matching the `chr3 HRG` pQTL in Iceland; see [`mecfs-cross-cohort-audit-2026/somascan-aptamer-checks`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026/tree/main/somascan-aptamer-checks)). Do not interpret `5412-53` signals as soluble CD27.
- **`Che/Lipkin Table S3D` young-female oxylipin / `sEH` lead:** Although NSAID-independent at Columbia `T0` (`6-keto-PGF1α -1.44 SD, p = 0.0033`), the signal vanishes 24h later at Columbia `T1` (`p = 0.994`), fails **`0/5`** Metabolon external replications in young females (`12,13-diHOME` NSAID-free `+0.471`, opposite sign), shows lower (not higher) sEH `diHOME/EpOME` ratios (`p = 0.0027`, wrong sign for sEH inhibitors), and its apparent `PTGIS` GWAS hit is the chr20 LD tail of DecodeME's `CSE1L`/`B4GALT5` locus (`P = 9.5e-12`).
- **Universal / genetically causal ME/CFS hepcidin (`HAMP`) pathophysiology:** collapses completely after biochemical menopause (`FSH`-High IPD `-0.112 SD, p = 0.530`; `Case × FSH_High +0.798 SD, p = 0.0048`), inverts in men (`3×` higher NIH ferritin), inverts in Zurich 6M Long COVID women (`+0.607 SD`), and is **100% null in core-iron MR (`p = 0.906`)** after exposing directional horizontal pleiotropy in naive 33-SNP ferritin IVW (`Egger intercept p = 0.0097`). Retained strictly as **acquired pre-menopausal NAID** (module `#6`).
- **`AFG3L2 p.Leu772Phe` (`rs117182113`) rare-variant mitochondrial anchor:** failed independent non-UKB replication across US veterans (`3,891` cases, `OR 0.97`) and FinnGen R13 PVFS (`314` cases, `OR 0.72`; combined `OR = 0.95 [0.65–1.40], p = 0.60`).
- **ME/CFS-specific classical HLA signals (`HLA-DQA1*05:01`, Norwegian `HLA-C*07:04`, class I `-21M`/`B*57:01`):** `C*07:04` refuted (`OR 1.04` vs `2.1`), `DQA1*05:01` reflects a `5.1%` vs `1.0%` separate-typing missingness artifact, and weak class I signals collapse to chance (`mean z² 1.99 -> 1.17`) once depression/fibromyalgia liability is subtracted.
- **`HEAL2` 115-gene "rare-variant replication":** no excess ME/CFS common-variant signal (`p = 0.084`; wider list `p = 0.33` ME/CFS vs `p = 0.0004` schizophrenia) — generic neuronal list overlap.
- **Free plasma `MetO / Met` ratio:** jumps `>2×` post-prandially and is flat across human NAC/thiol trials.
- **Resting `CKM` / `MYL3` / `NPPB` as cardiac-specific markers:** `CKM`/`MYL3` track skeletal disuse broadly; `NPPB` reflects platform/BMI confounding.
- **24h post-CPET EV `CLDN5` as blood-brain-barrier leakage:** appears in single-spin platelet-containing preps and disappears in platelet-depleted preps.
- **`DTI-ALPS` as a specific glymphatic marker:** genetically tracks crossing-fiber tensor geometry (`r_g = +0.827`) and is null in `DecodeME` (see [`mecfs-cross-cohort-audit-2026/dti-alps-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026/tree/main/dti-alps-2026)).

---

## Cohort Independence & Data Attribution

Every cross-cohort meta-analysis strictly separates independent laboratories, countries, and platforms. Duplicate deposits are audited explicitly before pooling (for example, `PAD000026/Log2Matrix.tsv` and Bergen `hoel_mmc2.xlsx` are verified identical across all `79 × 7,326` SomaScan entries with `max_abs_diff = 5.0e-9` and are **strictly counted once**).

| Independent Cohort | Country / Lab | Assays Used | Access Portal & Primary Citation / DOI |
|---|---|---|---|
| **Bergen (Hoel / Fluge & Mella)** | Norway (Haukeland Univ. Hosp.) | SomaScan 7K serum (`N=79`, `hoel_mmc2.xlsx` == `PAD000026`, counted once), Metabolon HD4/CLP (`N=118`), actigraphy, `RituxME` | Public supplements: Hoel et al., *JCI Insight* 2021 (`10.1172/jci.insight.149217`); Hoel et al. 2026; Fluge et al., *PLOS ONE* 2022/2024 |
| **Cornell CRC (Germain / Giloteaux / Hanson)** | USA multi-site (Cornell / Ithaca / NYC / LA) | SomaScan 7K plasma (`N=128`, raw file already `log2`), 4-timepoint Metabolon HD4 (`N=102` paired), wrist actigraphy, Germain 2018/2020 HD4 | Controlled access via **mapMECFS** (NIH/NINDS `U24NS105535`, RTI International); Germain et al. 2018/2020/2022; Giloteaux et al. |
| **Columbia (Che / Lipkin)** | USA (NYC & Stanford) | SomaScan 7K plasma (`N=70`), LC-MS amines/primary metabolites/lipids (`Col108`), Metabolomics Workbench `ST002000–ST002003` | Controlled access via **mapMECFS** (`U24NS105535`); Public MW `ST002000–ST002003`; Che et al. 2022/2025 |
| **NIH Intramural PI-ME/CFS (Walitt / Nath)** | USA (NIH Bethesda, `16-N-0058`) | SomaScan 1.3K plasma (`N=33`), Clinical Master Labs (`N=38`), PBMC Seahorse CPET, CSF HPLC catecholamines (Aregawi et al.) | Controlled access via **mapMECFS** (`U24NS105535`) & Walitt et al., *Nat Commun* 2024 (`10.1038/s41467-024-45107-3`) |
| **Utah BioMapAI (Xiong / Oh / BHC)** | USA (Bateman Horne Center & Jackson Lab) | Metabolon HD4 (`N=242`), Quest CBC/CRP, metagenomics, RAND-36 | Public GitHub/supplements: Xiong et al., *Cell Host Microbe* 2023 (`Zenodo 21302834`); Xiong et al., *Nat Med* 2025 (`10.1038/s41591-025-03788-3`) |
| **Zurich Long COVID (Cervia-Hasler / Boyman)** | Switzerland (Univ. Hospital Zurich) | SomaScan 7K serum (`N=113` 6M COVID + `39` HC; external Long COVID comparator, never pooled into Classic ME) | Public supplement: Cervia-Hasler et al., *Science* 2024 (`10.1126/science.adg7942`) |
| **UK & Sweden Olink 3072 (Liew / Openshaw)** | UK & Sweden | Olink Explore 3072 (`N=102` UK Pure LC/HC; `N=95` Sweden; external comparator, never pooled into Classic ME) | Public Zenodo [`14772494`](https://doi.org/10.5281/zenodo.14772494): Liew et al., *Nat Immunol* 2025 (`10.1038/s41590-025-02080-3`) |
| **Amsterdam / Cologne Muscle Biopsies** | Netherlands & Germany (`AGBRESA`) | Vastus lateralis histology, respirometry, metabolomics (ME/CFS, LC `PEM+`, 60-day healthy bed rest) | Public: Charlton & Wüst et al., *Nat Commun* 2026 (`10.1038/s41467-026-75725-y`, `Zenodo 20642303`); Appelman & Wüst et al., *Nat Commun* 2024 (`10.1038/s41467-023-44432-3`) |
| **Host Genetics & Reference QTLs** | UK, USA, Finland, Iceland, Multi-ancestry | `DecodeME` (`15,579` cases), US Veterans `MVP` (`GCST90479178`), `FinnGen R13` (`G6_POSTVIRFAT`), `UK Biobank` / `All of Us`, `Bell et al. 2021` iron GWAS, `SingleBrain` 757-brain sn-eQTLs, `Western 2024` CSF pQTLs | Public: Boutin et al., *medRxiv* 2025 (`10.1101/2025.08.06.25333109`, `OSF rgqs3`); Bell et al., *Commun Biol* 2021 (`10.1038/s42003-020-01575-z`); Zenodo `14908182`; `10.1038/s41588-024-01972-8` |

---

## Quick Start

```bash
pip install -r requirements.txt

# Public modules (run without controlled access — see each folder README for data paths/flags):
python neuronal-heritability-and-eqtls/reproduce.py --check afg3l2 --live-finngen --data-dir /path/to/public_gwas
python muscle-biopsy-vs-bedrest/reproduce.py --data-dir /path/to/public_muscle_tables
python randomized-human-perturbations/reproduce.py --check rituxme --rituxme-file /path/to/longterm.xlsx
python decodeme-partition-and-nulls/reproduce.py --decodeme-dir /path/to/decodeme
python immune-complexes-and-genetics/reproduce.py --check cic --cic-dir /path/to/PXD065439
python trial-and-wearable-engineering/reproduce.py --check all --live-faers

# Controlled-access modules (point to your local authorized mapMECFS / NIH copies):
python dynamic-cpet-and-csf/reproduce.py --check all --data-dir /path/to/authorized_dir
python proteomics-iron-lipids-clocks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw \
  --atlas-dir /path/to/gtex_and_hpa --zurich-dir /path/to/zurich_2024 --genetics-dir /path/to/bell_and_decodeme
python microbiome-imp-iml-rgnavus/reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
python resting-plasma-null-checks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw

# Conceptual mathematical appendix (self-contained, zero downloads):
python pem-bistability-theory/reproduce.py
```

---

## License

Released under the [MIT License](LICENSE) for scientific research, exploratory replication, and critical review only (not clinical or medical advice).
