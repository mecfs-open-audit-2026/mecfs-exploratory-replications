# Exploratory Cross-Cohort ME/CFS Replications, Tissue/Intervention Checks, and Trial Engineering

Standalone Python scripts testing skeletal-muscle biopsy contrasts, randomized human perturbations, mathematical PEM bistability, circulating immune complexes and genetics, trial/wearable engineering, dynamic post-exertion & CSF measurements, and resting-plasma confound checks across ME/CFS and Long COVID cohorts.

**Scope & transparency note:** These exploratory analyses originated from an extended AI-assisted systematic audit across public and authorized ME/CFS cohorts. Retrospective analyses are **hypothesis-generating and confound-filtering**, not causal proofs or treatment breakthroughs. This repository is intentionally separated from our standalone 100%-public published-paper forensic audits ([`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026)). No controlled-access files or individual participant identifiers are redistributed here.

To make verification straightforward, modules are grouped into **Tier A (100% public data or self-contained math/simulations — runnable today without controlled access)** and **Tier B (authorized `mapMECFS` / NIH data required)**.

---

## Tier A — 100% Publicly Reproducible (Run Today, No Controlled Access Needed)

| Folder | Public Data / Method | Summary of What `reproduce.py` Computes Directly |
|---|---|---|
| [`muscle-biopsy-vs-bedrest/`](muscle-biopsy-vs-bedrest/) | Charlton & Wüst (2026), AGBRESA 60d bed rest, Appelman & Wüst (*Nat Commun* 2024), optional public RNA-seq (`Aschman`, `GSE351443`, `GSE310858`) | Within-lab skeletal-muscle capillary-density DiD (ME/CFS vs 60d bed rest): **`-32.15%`** (`p = 3.63e-7`; female **`-33.13%`**, male **`-30.16%`**; complete-case `log(FCSA) + %Type I` adjusted **`-13.00%`**, `p = 0.043`; `+Sex -13.17%`). In Appelman LC PEM+: baseline `HPLA` (`-1.079 log2FC, FDR = 0.028`), `Citric acid` (`-0.554`), `ETS -31.2%`, `Complex II -30.4%`, `Amyloid +267.8%`; 24h `OXPHOS` DiD null (`-6.0%`), `SDH` DiD `-23.4%`; Day-7 blood joint `Cysteine + Cystine` z **`-0.909 SD`** (`p = 0.0091`, individual `FDR > 0.12`). Public RNA-seq shows selective `GSR`/`NQO1` drop (opposite to bed-rest `NQO1 +4.32`) while `MT-13` drops in both disease and healthy 20d bed rest (`13/13`). |
| [`randomized-human-perturbations/`](randomized-human-perturbations/) | 2 sleep-deprivation fMRI RCTs (`n = 78`, `n = 151`), Siltuximab RCT (Zenodo `7010937`) + COVACTA + Bergen pilot, `RituxME` (`PLOS ONE s004`), Erlangen `BC007`, CounterCOVID (`MOESM6`), 6 CKD HIF-PHI RCTs (`N = 9,343`) + `EFFECT-KTx` | Acute sleep deprivation shifts thalamo-sensorimotor connectivity **opposite** (`-0.0359`, `-0.0474`) to Berlin ME/CFS hyperconnectivity. Siltuximab shifts `HRG`/`CD27`/`MAP2K4` (`+0.2889` log2, attenuating to `+0.0337` after albumin); Bergen pilot shows `IgA > IgM` loss in `48/49` visits. `RituxME` (`n = 112`) treated composite SD is *lower* than placebo (`1.038` vs `1.595`, forcing counterfactual `r <= -0.759`) with washout covariance diff `-4.231` vs `+24` predicted. In Erlangen `BC007`/saline, `9/9` saline-arm patients who cleared both fAAbs remained severely fatigued (`FSS ≥ 5.67/7`, `8/9` Bell `≤ 40`). CounterCOVID `log2(CD248/ANTXR2)` shifts `-0.2025` (`p = 0.015`). CKD HIF-PHI (`VT -0.33`, `PF +0.01`) and `EFFECT-KTx` IV iron (`CIS -0.03 SD`) show null fatigue benefit despite Hb/ferritin gains. |
| [`pem-bistability-theory/`](pem-bistability-theory/) | Self-contained ODE & BVP integration (zero external downloads) | Shows a feedback model with a **unique healthy equilibrium at rest (`U = 0`, fold ratio `0.982 < 1`)** exhibits **two coexisting stable periodic cycles** under recurring daily demand (`0.0282–0.3398` model units/day; shooting vs collocation-BVP max diff `3.34e-10`). At `q = 0.10`, lower cycle `0.051–0.237` vs upper cycle `2.578–2.768`, separated by a single-pulse flip between `0.47` and `0.51`. Includes calibration-free middle-pair convexity checks. *Abstract model units only — no empirical mapping to steps/tasks yet.* |
| [`immune-complexes-and-genetics/`](immune-complexes-and-genetics/) | `PRIDE PXD065439`, `All of Us META3` HLA, `FinnGen R13`, `UKB Genebass 394k WES`, `DecodeME` + FM sleep-SD LDSC, `KMO` CSF/blood MR & GTEx v10 | `PXD065439` circulating immune complexes (`685` clean groups): `FCN3` (`O75636-2`) up in PCSCFS (`lfc +1.058, FDR = 0.00254`) and pooled (`+0.899, FDR = 0.00831`), `IGLV2-11` up in PCSCFS (`+1.654, FDR = 5.11e-7`) but null in ME (`p = 0.407`). `All of Us META3` shows `24` Bonf-sig MS HLA alleles vs `0` CFS (`HLA-DRB1*15:01` `Z_diff = +18.78, p = 1.13e-78`; FinnGen R13 `G6_POSTVIRFAT` is `314` cases / `460,581` controls). Genebass `394k WES` (`CFS_20002_1482`): `AFG3L2` UKB discovery (`p = 6.93e-7`, `pLoF|missense 1.25e-6`) — **not replicated outside UKB (`OR = 0.95 [0.65–1.40], one-sided p = 0.60`; downgraded)**; `ETFDH` suggestive (`5.76e-4`), synonymous & `G93` null. `DecodeME` tracks longer mean sleep (`+2.04 min`) without higher SD (`-0.14`) vs FM excess SD (`+2.31 min, p = 1.99e-4`). `KMO` `rs12079041-A` shifts CSF KYN (`+0.067`) and QA (`-0.168`) while blood is nearly flat (`-0.033`; `H3 = 0.99–1.00`), with null `DecodeME` MR (`OR ≈ 1.00`). |
| [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/) | CATlas brain/body snATAC-seq + `baselineLD v2.2`, `SingleBrain` (`Zenodo 14908182`, 757 brains), Western 2024 CSF pQTLs, `DecodeME`, `MVP CFS (GCST90479178)`, `FinnGen R13`, `HPO` + `MAGMA` | 4-compartment open-chromatin sLDSC: ME/CFS meta enriches `NEURON` (**`3.46 ± 1.06`**, `z = +2.20`) vs `IMMUNE` (**`-0.35 ± 1.22`**) compared with autoimmune MS/RA/psoriasis (`8.2–8.8×` `IMMUNE`), but attenuates to **`2.67 ± 1.55`** (`z = +0.40`, NS) after full covariate subtraction while `UKB participation` shows `4.23 ± 0.59`. `SingleBrain` 757-brain sn-eQTLs colocalise `14` genes across `7` loci (`STAU1` `Ext H4 = 0.920`, `UGP2` `Ext/Ast/IN H4 = 0.978–0.985`, lead `rs6546029 OR = 1.074`, neuron vs other `OR = 1.77, p = 0.165` NS; `0` druggable ME-specific targets); Western 2024 CSF cis-pQTL lead lookup highlights `EPHB1` (`rs4955461`, `z = +5.08, FDR = 3.95e-4, OR = 1.059`). Clean non-replications/nulls: **`AFG3L2 p.Leu772Phe` (`rs117182113`)** null outside UKB (`OR = 0.95 [0.65–1.40], one-sided p = 0.60`), Long COVID **`FOXP4 rs9367106-C`** null (`OR = 0.96 [0.87–1.05], p = 0.34`), and `4,067` Mendelian HPO terms MAGMA scan yields **`0` clinically coherent hits** (exercise intolerance `p = 0.088`, mitochondrial `p = 0.30`, autoimmunity `p = 0.43`; positive controls SCZ `16`, BMI `11`, pain `9`). |
| [`trial-and-wearable-engineering/`](trial-and-wearable-engineering/) | Self-contained simulations + public Bergen `PLOS ONE 2022` (`s003/s005/s006`) + `LINCS L1000` (`33,608` perturbations) + live `OpenFDA FAERS` (`21.05M` reports) | Demonstrates per-day ranking sign-flip (`+0.0999 -> -0.1073`, PM leak `+171.3%`), lag-heavy RHR filter sign-flip (`D2 -0.031 -> +0.022`), and Karvonen `50% HRR` vs Workwell `RHR+15` chronotropic-incompetence overshooting (`100%` vs `0%` over synthetic ATHR at `CI = 0.62`). On public Bergen actigraphy, `28d log(Steps)` achieves `r(0,24w) = 0.899` (`2.66×` efficiency vs `7d Raw Steps`) and Fitbit overcounts SenseWear by `+982 steps/d` (median `+30.0%`). Across `33,608` LINCS perturbations, cross-tissue tracks antagonize (`Mono↔Muscle ρ = -0.414`, `Vasc↔Muscle -0.429`) with `0/33,608` monotherapy FDR `< 0.05`. Live OpenFDA FAERS reproduces disproportionate supine HTN for midodrine (`HCP ROR 476.4`) and fludrocortisone (`359.4`), hypophosphataemia for IV FCM (`447.2`) vs IV FDI (`59.6`), and metoclopramide/haloperidol/`S. boulardii` safety signals. |
| [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | `DecodeME` (`OSF rgqs3`), HPA Monaco, `Siletti (2023)`, public GWAS comparators | Exploratory 3-way conditional LDSC partition (`56.1%` shared FM+Dep, `11.4%` ascertainment, `32.5%` residual ME-unique, `Z_jk = 4.73`, led by `UNC13C`, `BTN3A2`, `H4C6`, `CA10`), hypothesis-generating `Siletti (2023)` `Astrocytes_Only` divergence (`t_diff = +3.49, BH-FDR = 0.0066`; `0.0185` genome-wide), `IDO2`/`MTHFR` germline bounds, and `TRPM3` resting bulk NK-cell RNA (`0.0 nTPM`) + `0/3,249` GWAS hits (does not test patch-clamp electrophysiology). |

---

## Tier B — Controlled-Access Cross-Cohort Checks (`mapMECFS` / NIH Required)

| Folder | Data Access Required | Summary of What `reproduce.py` Computes Directly From Authorized Files |
|---|---|---|
| [`dynamic-cpet-and-csf/`](dynamic-cpet-and-csf/) | **Authorized** (`--data-dir`: `mapMECFS` Cornell CPET proteomics/metabolomics, NIH `16N0058` PBMC Seahorse & HPLC CSF) | 24h post-CPET slow-twitch `MYBPC1 (7648-9)` (`N = 124`, `+TubeQC+GlobalMed β = -0.2255, p = 3.67e-5, WC3 = 0.00058`, 5/5 sex/site strata negative); `~24.5h` repeat `D2-POST|D1-POST` `Fumarate` (`+Lac+Suc β = -0.3095, p = 3.39e-4`; 1:1 lactate-matched `30` pairs `p = 1.54e-3`, attenuating for cumulative `D2-POST|D1-PRE`); NIH PBMC Seahorse null at `24h`/`48h` with exploratory `72h` drop (`Basal p = 0.045, perm = 0.021, WC3 = 0.294`); drug-free targeted HPLC CSF `MHPG` (`-11.9%, FDR = 0.040`), `DHPG` (`-23.2%, FDR = 0.040`), `DOPA`/`DOPAC` (`FDR = 0.040`), `HVA` null (`p = 0.359`); Cornell SomaScan dual-dilution artifact (`Renin` `95.8%`/`96.5%`, `EPO` `73.6%`/`77.5%`, `2,403/6,406` probes `>50%` variance predicted on both days). |
| [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | **Authorized** (`--data-dir`: `mapMECFS`, `BioMapAI`, `Hoel`, `Zenodo 21302834`) | Cross-cohort replication of *R. gnavus* (`4/4` shotgun `N = 553, +0.539 SD, p = 8.09e-8`) and indolelactate (`ILA`, `6/6` US + Bergen `q = 0.00074`), plus separation of dynamic `~24.5h` post-CPET imidazole propionate (`ImP`, `93.8%` repeatable shift; PPI-free oral-gut → `ImP` `p = 6.54e-4`) from trait-stable imidazole lactate (`ImL`, `24h ICC = 0.915`, `2-yr ICC = 0.852`, Bergen `q = 0.011`). |
| [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | **Authorized** (`--mapmecfs-dir` + public `Hoel`, `Zenodo 14772494`, `MW`, `Appelman`) | Separates activity-orthogonal `MMP9` (`-0.541 SD` ME; `-0.394` UK-LC) & `ANGPT2` (`-0.722` UK-LC) from disuse-attenuated `COMP`/`CKM`/`MYL3`/`RTN4R-LEP-MXRA8-CD248` (`56%–123%` attenuation; note `CKM`/`MYL3` are skeletal-disuse rather than cardiac-specific); 4-cohort female hepcidin (`HAMP`) depression (`132/86, -0.532 SD, q = 0.00253`; continuous-age `<50 y` `q = 0.081`; NIH ferritin `rho = +0.784`); cross-cohort choline, `PC(P-16:0/18:2)`, resting `C6-DC/C11` (`5/5`); and `0/9` accelerated HC-trained organ aging clocks. |
| [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | **Authorized** (`--mapmecfs-dir` + public `Hoel`, `Zenodo 14772494`, `MW`) | Resting bulk-plasma/serum null checks and medication/platelet confound audits across eight widely discussed panels: soluble coagulation/complement proteins (`0/69` pass FDR+LOCO; does not test microscopy microclots), "Mold/CIRS" markers (`MMP9` opposite-sign; `TGFB1`/`SERPINE1` platelet-driven), intestinal-barrier/LPS markers, kallikrein–kinin proteins, resting basal `TPSAB1`, steroidome, peripheral serotonin (`68%–91%` SSRI drop + `PF4`/`PPBP` platelet variance; SSRI-free TOST-null `p = 0.0127`), and out-of-sample Category-I amino acids. |

---

## Notable Signals Tested and Downgraded (Not Promoted Here)

During cross-cohort stress-testing, several initially attractive signals failed confound controls and were intentionally excluded from positive claims:
- **Free plasma `MetO / Met` ratio:** jumps `>2×` post-prandially and moves minimally across human thiol/NAC trials.
- **Resting `CKM` / `MYL3` / `NPPB` as cardiac-specific markers:** `CKM`/`MYL3` track skeletal mobility/disuse broadly; `NPPB` reflects platform/BMI confounding rather than myocardial necrosis.
- **24h post-CPET EV `CLDN5` as blood-brain-barrier leakage:** appears in single-spin platelet-containing preps and disappears in platelet-depleted preps.
- **`DTI-ALPS` as a specific glymphatic marker:** genetically tracks crossing-fiber tensor geometry (`λ2 - λ3`, `r_g = +0.827`) and is null in `DecodeME` (see [`mecfs-cross-cohort-audit-2026/dti-alps-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026/tree/main/dti-alps-2026)).
- **`AFG3L2 p.Leu772Phe` (`rs117182113`) as a mitochondrial rare-variant anchor:** reached exome-wide significance in UK Biobank Genebass self-reported CFS (`p = 6.93e-7`), but independent non-UKB replication in US veterans CFS (`3,891` cases, `OR = 0.97 [0.65–1.44]`) and FinnGen R13 PVFS (`314` cases, `OR = 0.72 [0.14–3.60]`) is completely null (`combined OR = 0.95 [0.65–1.40], one-sided p = 0.60`), pointing to winner's curse (see [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/)).

---

## Quick Start

```bash
pip install -r requirements.txt

# Tier A — self-contained / live public runs (no controlled access required):
python pem-bistability-theory/reproduce.py
python trial-and-wearable-engineering/reproduce.py --check all --live-faers
python muscle-biopsy-vs-bedrest/reproduce.py --data-dir /path/to/public_muscle_tables
python randomized-human-perturbations/reproduce.py --check rituxme --rituxme-file /path/to/longterm.xlsx
python immune-complexes-and-genetics/reproduce.py --check cic --cic-dir /path/to/PXD065439
python neuronal-heritability-and-eqtls/reproduce.py --check afg3l2 --mvp-cfs-file /path/to/GCST90479178.tsv.gz --live-finngen
python decodeme-partition-and-nulls/reproduce.py --decodeme-dir /path/to/decodeme

# Tier B — authorized multi-cohort modules (point to your local authorized copies):
python dynamic-cpet-and-csf/reproduce.py --check all --data-dir /path/to/authorized_dir
python microbiome-imp-iml-rgnavus/reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
python proteomics-iron-lipids-clocks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw --atlas-dir /path/to/gtex_and_hpa
python resting-plasma-null-checks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```

See each subfolder's `README.md` for exact upstream URLs, CLI flags, and scope caveats.

---

## Data Access, Acknowledgments, and Citations

Researchers running the Tier B scripts must obtain their own access directly from the upstream repositories and cite the primary studies and data portals:

- **mapMECFS Data Portal:** Controlled-access US cohorts were accessed via **mapMECFS** (supported by NIH/NINDS grant `U24NS105535`, operated by RTI International), including studies contributed by Cornell University (`Germain` / `Hanson`), Columbia University (`Che` / `Lipkin`), and the NIH Intramural ME/CFS Study (`16N0058`, Walitt et al.).
- **DecodeME & Public Genetics:** Boutin, Bretherick, Devereux-Cooke, Ponting et al., *medRxiv* (2025), DOI `10.1101/2025.08.06.25333109` (`OSF rgqs3`); US Veterans Million Veteran Program (`GCST90479178`); `All of Us` Research Program; UK Biobank / Genebass (`394k WES`); FinnGen R13; Kerrebijn et al., *Nat Med* (2026); Lammi et al., *Nat Genet* (2025); SingleBrain (`Zenodo 14908182`); CATlas snATAC-seq (Li et al., *Science* 2023; Zhang et al., *Cell* 2021); Western et al., *Nat Genet* (2024); Human Phenotype Ontology & MAGMA; Human Protein Atlas; Siletti et al., *Science* (2023); GTEx v8/v10.
- **Muscle, Perturbation, Proteomics & Actigraphy Public Sources:** Charlton & Wüst (2026); Appelman & Wüst, *Nat Commun* (2024); AGBRESA 60-day bed rest; `PRIDE PXD065439`; Fluge et al., *PLOS ONE* (2024) (`RituxME`) & *PLOS ONE* (2022) (Bergen actigraphy); Zenodo `7010937` (Siltuximab); `COVACTA`; Erlangen `BC007`; CounterCOVID; `EFFECT-KTx`; `LINCS L1000`; `OpenFDA FAERS`; Liew et al., *Nat Immunol* (2025, `Zenodo 14772494`); Hoel et al., *JCI Insight* (2021 / 2026); Xiong et al. (2023 / 2025); Metabolomics Workbench (`ST002000–ST002003`, `ST000450`).

---

## License

Released under the [MIT License](LICENSE) for scientific research, exploratory replication, and critical review only (not clinical or medical advice).
