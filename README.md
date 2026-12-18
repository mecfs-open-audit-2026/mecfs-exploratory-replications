# Exploratory Cross-Cohort ME/CFS Replications and Confound Checks

Standalone Python scripts testing cross-cohort replications, deconditioning/medication confounds, and resting-baseline null controls across ME/CFS GWAS, proteomics, metabolomics, and stool metagenomics datasets.

**Scope & transparency note:** These exploratory analyses originated from an extended AI-assisted systematic audit across public and authorized ME/CFS cohorts. Retrospective cross-sectional omics analyses are **hypothesis-generating and confound-filtering**, not causal proofs or treatment breakthroughs. Because three of the four modules require authorized controlled-access files (e.g. `mapMECFS`), this repository is kept separate from our standalone 100%-public published-paper audits ([`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026)). No controlled-access files or individual participant identifiers are redistributed here.

---

## Modules

| Folder | Data Access Required | Summary of What `reproduce.py` Computes Directly From Raw Files |
|---|---|---|
| [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | **100% Public** (`DecodeME` OSF + HPA + public GWAS) | Exploratory 3-way conditional LDSC partition (`56.1%` shared FM+Dep, `11.4%` ascertainment, `32.5%` residual ME-unique, `Z_jk = 4.73`, led by `UNC13C`, `BTN3A2`, `H4C6`, `CA10`), hypothesis-generating `Siletti (2023)` `Astrocytes_Only` divergence (`t_diff = +3.49`, `BH-FDR = 0.0066`; `0.0185` genome-wide), `IDO2`/`MTHFR` additive/recessive/comp-het germline bounds, and `TRPM3` resting bulk NK-cell RNA (`0.0 nTPM`) + `0/3,249` GWAS hits (does not test patch-clamp electrophysiology). |
| [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | **Authorized** (`--data-dir`: `mapMECFS`, `BioMapAI`, `Hoel`, `Zenodo 21302834`) | Cross-cohort replication of *R. gnavus* (`4/4` shotgun `N = 553, +0.539 SD, p = 8.09e-8`) and indolelactate (`ILA`, `6/6` US + Bergen `q = 0.00074`), plus separation of dynamic 24h post-CPET imidazole propionate (`ImP`, `93.8%` repeatable shift; PPI-free oral-gut → `ImP` `p = 6.54e-4`) from trait-stable imidazole lactate (`ImL`, `24h ICC = 0.915`, `2-yr ICC = 0.852`, Bergen `q = 0.011`). |
| [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | **Authorized** (`--mapmecfs-dir` + public `Hoel`, `Zenodo 14772494`, `MW`, `Appelman`) | Separates activity-orthogonal `MMP9` (`-0.541 SD` ME; `-0.394` UK-LC) & `ANGPT2` (`-0.722` UK-LC) from disuse-attenuated `COMP`/`CKM`/`MYL3`/`RTN4R-LEP-MXRA8-CD248` (`56%–123%` attenuation); 4-cohort female hepcidin (`HAMP`) depression (`132/86, -0.532 SD, q = 0.00253`; continuous-age `<50 y` `q = 0.081`; NIH ferritin `rho = +0.784`); cross-cohort choline, `PC(P-16:0/18:2)` (attenuating with `SF-36 PF`), and resting `C6-DC/C11` (`5/5`); and `0/9` accelerated HC-trained organ aging clocks. |
| [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | **Authorized** (`--mapmecfs-dir` + public `Hoel`, `Zenodo 14772494`, `MW`) | Resting bulk-plasma/serum null checks and medication/platelet confound audits across eight widely discussed panels: soluble coagulation/complement proteins (`0/69` pass FDR+LOCO; does not test microscopy microclots), "Mold/CIRS" markers (`MMP9` opposite-sign; `TGFB1`/`SERPINE1` platelet-driven), intestinal-barrier/LPS markers, kallikrein–kinin proteins, resting basal `TPSAB1` (does not replace flare tryptase/ddPCR), steroidome, peripheral serotonin (`68%–91%` SSRI drop + `PF4`/`PPBP` platelet variance; SSRI-free TOST-null `p = 0.0127`), and out-of-sample Category-I amino acids. |

---

## Quick Start

```bash
pip install -r requirements.txt

# 100% public DecodeME module:
python decodeme-partition-and-nulls/reproduce.py --decodeme-dir /path/to/decodeme

# Authorized multi-cohort modules (point to your local authorized copies):
python microbiome-imp-iml-rgnavus/reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
python proteomics-iron-lipids-clocks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw --atlas-dir /path/to/gtex_and_hpa
python resting-plasma-null-checks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```

---

## Data Access, Acknowledgments, and Citations

Researchers running the authorized multi-cohort scripts must obtain their own access directly from the upstream repositories and cite the primary studies and data portals:

- **mapMECFS Data Portal:** Controlled-access US cohorts were accessed via **mapMECFS** (supported by NIH/NINDS grant `U24NS105535`, operated by RTI International), including studies contributed by Cornell University (`Germain` / `Hanson`), Columbia University (`Che` / `Lipkin`), and the NIH Intramural ME/CFS Study.
- **DecodeME & Genetics Comparators:** Boutin, Bretherick, Devereux-Cooke, Ponting et al., *medRxiv* (2025), DOI `10.1101/2025.08.06.25333109` (`OSF rgqs3`); Human Protein Atlas (HPA) Monaco immune RNA-seq; Siletti et al., *Science* (2023) brain snRNA-seq; Kerrebijn et al., *Nat Med* (2026) (`FM no-UKB`); FinnGen R13; Neale UKB; Locke et al., *Nature* (2015); `BaselineLD v2.2`; GTEx v8.
- **UK Olink 3072 Pure Long COVID:** Liew et al., *Nature Immunology* (2025), `Zenodo 14772494`.
- **Bergen, BioMapAI, Metabolomics Workbench, Muscle & Microbiome Cohorts:** Hoel et al., *JCI Insight* (2021 / 2026); Xiong et al. (2023 / 2025, BioMapAI / Bateman Horne); Guo et al. (2023); Appelman et al., *Nat Commun* (2024); Metabolomics Workbench (`ST002000–ST002003`, `ST000450`); NIH Intramural shotgun (`Zenodo 21302834`).

---

## License

Released under the [MIT License](LICENSE) for scientific research, exploratory replication, and critical review only (not clinical or medical advice).
