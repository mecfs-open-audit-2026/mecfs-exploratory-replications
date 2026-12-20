# Exploratory Cross-Cohort ME/CFS Analyses, Perturbation Checks, and Negative Controls

Standalone Python scripts testing where ME/CFS biology actually holds up — across genetics, skeletal muscle biopsies, randomized human interventions, post-exertion dynamics, cerebrospinal fluid, proteomics, metabolomics, microbiome, and clinical-trial engineering.

*Scope & transparency note:* These analyses originated from an AI-assisted systematic audit across public and authorized ME/CFS datasets. Observational analyses are **hypothesis-generating and confound-filtering**, not causal proofs or cures. Pure published-paper forensic audits are kept in a separate 100%-public repo ([`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026)). No controlled-access files or participant identifiers are redistributed here.

---

## Modules (Ordered by Scientific Importance)

| # | Module | Access | Plain-English Takeaway (Computed Directly From Raw / Upstream Files) |
|---:|---|---|---|
| 1 | [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/) | **Public** | **Inherited ME/CFS risk sits in forebrain neurons (`3.4×`), NOT resting or stimulated immune cells (`0×`, vs `10–46×` in MS/RA/psoriasis) and NOT classical HLA.** Also refutes Norwegian `HLA-C*07:04` (`OR 1.04` vs `2.1`), flags DecodeME `DQA1*05:01` as a separate-typing missingness artifact (`5.1%` vs `1.0%`), shows `HEAL2` is generic neuronal overlap (`p = 0.084`), rules out `AFG3L2` (`OR 0.95`), `FOXP4` (`OR 0.96`), and `4,067` Mendelian terms, and maps brain sn-eQTLs (`STAU1`, `UGP2`, CSF `EPHB1`) with zero druggable ME-specific target yet. |
| 2 | [`muscle-biopsy-vs-bedrest/`](muscle-biopsy-vs-bedrest/) | **Public** | **ME/CFS skeletal muscle loses `32%` capillary density relative to 60 days of healthy bed rest — replicating in both sexes independently (`-33.1%` F, `-30.2%` M).** Survives fiber-size and `%Type I` adjustment (`-13.0%, p = 0.043`). In Appelman Long COVID PEM+ biopsies: lower `HPLA`/`Citrate`/Complex II/ETS, `+268%` muscle amyloid, selective `GSR`/`NQO1` drop (opposite to bed rest), and Day-7 joint thiol depletion (`-0.91 SD`; individual `FDR > 0.12`). `MT-13` drops in both disease and 20d bed rest. |
| 3 | [`randomized-human-perturbations/`](randomized-human-perturbations/) | **Public** | **Human intervention trials narrow mechanisms far better than resting blood snapshots.** Acute sleep loss flips Berlin's thalamic MRI hyperconnectivity (`-0.036`, `-0.047`); clearing GPCR autoantibodies leaves `9/9` saline-arm patients severely fatigued (`FSS ≥ 5.67/7`); `RituxME` variance (`SD 1.04` vs `1.59`) and washout covariance rule out large cancelling hidden responders; Siltuximab IL-6 blockade shifts Bergen's `HRG`/`CD27`/`MAP2K4` pattern; and 6 CKD HIF-PHI (`N = 9,343`) + `EFFECT-KTx` IV iron trials show null fatigue gains despite Hb/ferritin rises. |
| 4 | [`dynamic-cpet-and-csf/`](dynamic-cpet-and-csf/) | **mapMECFS / NIH** | **Signals that actually show up after exertion or in spinal fluid — plus a major SomaScan dilution warning.** Reproduces 24h post-CPET slow-twitch `MYBPC1` (`p = 3.7e-5`, 5/5 sex/site), `~24.5h` lactate-matched `Fumarate` (`p = 1.5e-3`), exploratory `72h` PBMC Seahorse drop (`p = 0.045`), and drug-free HPLC CSF catecholamine depletion (`MHPG -11.9%`, `DHPG -23.2%`, `FDR = 0.040`). Also flags Cornell SomaScan dual-dilution drift (`95.8%` Renin, `73.6%` EPO, `>50%` variance in `2,403/6,406` probes on both days). |
| 5 | [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | **Public** | **Decomposes `DecodeME` into shared fibromyalgia/depression (`56%`), volunteer ascertainment (`11%`), and residual ME-specific signal (`33%`), while ruling out `IDO2`/`MTHFR`/`TRPM3` germline/bulk-RNA claims.** Notes exploratory `Astrocytes_Only` divergence (`FDR = 0.0066`) and clarifies `TRPM3` resting bulk NK RNA (`0.0 nTPM`) does not test patch-clamp channel electrophysiology. |
| 6 | [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | **mapMECFS + Public** | **Separates real activity-independent protein/iron shifts from plain disuse, and rules out accelerated organ aging (`0/9` clocks).** `MMP9` (`-0.54 SD`) and `ANGPT2` (`-0.72 SD` UK-LC) stay activity-orthogonal while `COMP`/`CKM`/`MYL3` attenuate `56–123%` with disuse; female hepcidin (`HAMP`) is depressed across 4 cohorts (`q = 0.0025`, ferritin `rho = +0.78`; `<50y q = 0.081`). |
| 7 | [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | **mapMECFS + Public** | **Replicates higher *R. gnavus* (`4/4` cohorts, `p = 8e-8`) and lower indolelactate (`6/6`, `q = 0.0007`), and splits dynamic post-CPET `ImP` from trait-stable `ImL`.** Imidazole propionate (`ImP`) shifts repeatably `~24.5h` after exertion (`93.8%`, PPI-free oral-gut link), whereas imidazole lactate (`ImL`) stays trait-stable (`24h ICC = 0.92`, `2-yr ICC = 0.85`). |
| 8 | [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | **mapMECFS + Public** | **Clears resting bulk-plasma versions of 8 popular theories and exposes major medication/platelet confounds.** Null at rest for soluble clotting proteins (`0/69`; does not test microscopy microclots), mold/CIRS, LPS/gut-barrier, bradykinin, basal `TPSAB1`, steroidome, and resting serotonin (`68–91%` SSRI drop + platelet variance; SSRI-free TOST-null `p = 0.013`). |
| 9 | [`immune-complexes-and-genetics/`](immune-complexes-and-genetics/) | **Public** | **Unmined circulating immune complexes (`FCN3` `FDR = 0.0025`, post-COVID `IGLV2-11` `FDR = 5e-7`), `All of Us` HLA-vs-MS split (`p = 1.1e-78`), sleep-variability divergence from fibromyalgia (`+2.31 min`), and `KMO` CSF-vs-blood dissociation (`DecodeME` MR null).** *Note:* UKB WES `AFG3L2` (`p = 6.9e-7`) failed independent replication (`OR = 0.95`, see module `#1`). |
| 10 | [`trial-and-wearable-engineering/`](trial-and-wearable-engineering/) | **Public** | **Practical clinical-trial and drug-safety engineering.** `28-day log(Steps)` gives `2.66×` trial efficiency over `7-day` raw steps (Fitbit overcounts SenseWear by `+982 steps/d`); Karvonen `50% HRR` pacing overshoots in chronotropic incompetence (`100%` vs `0%` Workwell `RHR+15`); `0/33,608` LINCS drugs overcome cross-tissue antagonism (`ρ = -0.41`); live OpenFDA FAERS (`21M` reports) flags midodrine/fludrocortisone supine HTN and IV FCM hypophosphatemia. |
| 11 | [`pem-bistability-theory/`](pem-bistability-theory/) | **Public** | **Toy mathematical ODE showing how daily activity load can trap a system in a chronic PEM cycle even when full rest has a unique healthy state.** Zero downloads; exact shooting vs BVP agreement (`3.3e-10`) + calibration-free convexity test. *Abstract model units only — no empirical mapping to daily steps/tasks yet.* |

---

## Notable Signals Tested and Downgraded (Not Promoted Here)

Cross-cohort stress-testing killed several initially attractive leads, kept here explicitly so others don't waste time on them:
- **`AFG3L2 p.Leu772Phe` (`rs117182113`) rare-variant mitochondrial anchor:** failed independent non-UKB replication across US veterans (`3,891` cases, `OR 0.97`) and FinnGen R13 PVFS (`314` cases, `OR 0.72`; combined `OR = 0.95 [0.65–1.40], p = 0.60`).
- **ME/CFS-specific classical HLA signals (`HLA-DQA1*05:01`, Norwegian `HLA-C*07:04`, class I `-21M`/`B*57:01`):** `C*07:04` refuted (`OR 1.04` vs `2.1`), `DQA1*05:01` reflects a `5.1%` vs `1.0%` separate-typing missingness artifact, and weak class I signals collapse to chance (`mean z² 1.99 -> 1.17`) once depression/fibromyalgia liability is subtracted.
- **`HEAL2` 115-gene "rare-variant replication":** no excess ME/CFS common-variant signal (`p = 0.084`; wider list `p = 0.33` ME/CFS vs `p = 0.0004` schizophrenia) — generic neuronal list overlap.
- **Free plasma `MetO / Met` ratio:** jumps `>2×` post-prandially and is flat across human NAC/thiol trials.
- **Resting `CKM` / `MYL3` / `NPPB` as cardiac-specific markers:** `CKM`/`MYL3` track skeletal disuse broadly; `NPPB` reflects platform/BMI confounding.
- **24h post-CPET EV `CLDN5` as blood-brain-barrier leakage:** appears in single-spin platelet-containing preps and disappears in platelet-depleted preps.
- **`DTI-ALPS` as a specific glymphatic marker:** genetically tracks crossing-fiber tensor geometry (`r_g = +0.827`) and is null in `DecodeME` (see [`mecfs-cross-cohort-audit-2026/dti-alps-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026/tree/main/dti-alps-2026)).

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
python pem-bistability-theory/reproduce.py

# Controlled-access modules (point to your local authorized mapMECFS / NIH copies):
python dynamic-cpet-and-csf/reproduce.py --check all --data-dir /path/to/authorized_dir
python proteomics-iron-lipids-clocks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw --atlas-dir /path/to/gtex_and_hpa
python microbiome-imp-iml-rgnavus/reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
python resting-plasma-null-checks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```

---

## Data Access, Acknowledgments, and Citations

Researchers running the controlled-access scripts must obtain authorization directly from upstream repositories and cite the primary studies and data portals:

- **mapMECFS Data Portal:** Controlled-access US cohorts were accessed via **mapMECFS** (NIH/NINDS grant `U24NS105535`, operated by RTI International), including studies contributed by Cornell University (`Germain` / `Hanson`), Columbia University (`Che` / `Lipkin`), and the NIH Intramural ME/CFS Study (`16N0058`, Walitt et al.).
- **DecodeME & Public Genetics:** Boutin, Bretherick, Devereux-Cooke, Ponting et al., *medRxiv* (2025, `OSF rgqs3`); `All of Us`; UK Biobank / Genebass (`394k WES`); Million Veteran Program (MVP); FinnGen R13; UCLA ATLAS; SingleBrain (757-brain sn-eQTLs, Zenodo `14908182`); CATLAS / Li (2023) & Zhang (2021) & Calderon stimulated-immune chromatin; Western et al. (2024) CSF pQTLs; Kerrebijn et al. (*Nat Med* 2026); Human Protein Atlas; Siletti et al. (*Science* 2023); GTEx v8/v10; HPO.
- **Muscle, Perturbation, Proteomics & Actigraphy Public Sources:** Charlton & Wüst (2026); Appelman & Wüst (*Nat Commun* 2024); AGBRESA 60d bed rest; `PRIDE PXD065439`; Fluge et al. (*PLOS ONE* 2024 `RituxME` & *PLOS ONE* 2022 Bergen actigraphy); Zenodo `7010937` (Siltuximab); `COVACTA`; Erlangen `BC007`; CounterCOVID; `EFFECT-KTx`; `LINCS L1000`; `OpenFDA FAERS`; Liew et al. (*Nat Immunol* 2025, `Zenodo 14772494`); Hoel et al. (*JCI Insight* 2021/2026); Xiong et al. (2023/2025); Metabolomics Workbench (`ST002000–ST002003`, `ST000450`).

---

## License

Released under the [MIT License](LICENSE) for scientific research, exploratory replication, and critical review only (not clinical or medical advice).
