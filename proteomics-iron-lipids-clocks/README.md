# Activity-Orthogonal Proteomics, Female Iron/Hepcidin, Lipids, and Organ Clocks

Cross-cohort replication and deconditioning/activity-orthogonality tests directly on raw proteomics and metabolomics matrices across US, Norwegian, and UK cohorts. Prior studies have reported lower plasmalogens and choline in ME/CFS; this script tests cross-cohort replication alongside actigraphy/unloading attenuation (`MMP9`/`ANGPT2` vs `COMP`/`CKM`/`MYL3`/`RTN4R-LEP-MXRA8-CD248`), 4-cohort female hepcidin (`HAMP`) depression, and HC-trained organ aging clocks.

## Live-Verified Findings

- **Activity-orthogonal `MMP9`/`ANGPT2` vs. disuse-attenuated proteins:** Across four Classic ME/CFS SomaScan cohorts and separated UK Olink 3072 Pure Long COVID (**Liew et al., *Nat Immunol* 2025**, `Zenodo 14772494`), `MMP9` (`4-ME -0.541 SD, p = 1.76e-6`; UK-LC `-0.394, p = 0.038`) and `ANGPT2` (UK-LC `-0.722, p = 6.22e-5`) are orthogonal to baseline activity and the `RTN4R`/`LEP`/`MXRA8`/`CD248` unloading axis (`r_axis = -0.018` / `-0.005`; Cornell activity attenuation `-6%`). By contrast, `COMP`, `CKM`, `MYL3`, and `RTN4R`/`LEP`/`MXRA8`/`CD248` attenuate `56%–123%` with actigraphy or track Bergen steps and are null in UK-LC (`p = 0.32–0.86`). This establishes activity orthogonality, not causal mediation.
- **Female `HAMP` (hepcidin) & ferritin:** In women across four SomaScan cohorts (`132/86`; `131/86` outlier-trimmed), `HAMP` is reduced (`-0.532 SD, p = 0.000106`, within-panel `q = 0.00253, I² = 0%`; `Case × SexF p = 0.000851`; men null `p = 0.120`). Restricting strictly to the three continuous-age cohorts (`<50 y`, excluding Cornell ordinal age bins) yields `-0.579 SD, p = 0.0142, q = 0.081`. Paired NIH clinical ferritin tracks `HAMP` (`rho = +0.784, p = 7.06e-5` in women; `21.0` vs `43.0 µg/L`) without excess WHO anemia (`p = 0.582`). Observational only; whether iron repletion improves clinical outcomes requires randomized evidence (`IRON-ME`, `DRKS00039991`, is observational).
- **Choline, `PC(P-16:0/18:2)`, and resting `C6-DC/C11`:** Choline is reduced across US plasma (`k = 7, -0.186 SD, p = 0.0050`), Bergen (`FC = 0.883, q = 0.00074`), and Appelman muscle (rest `-0.693 SD, p = 0.021`; `+24h` PEM `-0.703 SD, p = 0.020`). `PC(P-16:0/18:2)` is reduced in `4/4` assayed cohorts (`N = 533, -0.393 SD, p = 4.55e-6`, `1,005`-lipid Bonferroni `0.0046`; Bergen CLP `PE(P-16:0/18:2) FC = 0.850, q = 0.031`) but attenuates with Utah `SF-36 PF` (`p = 0.087`). Resting `C6-DC/C11` is elevated across four US HD4 cohorts (`1.40–1.55×`) and Bergen (`1.71×`), inverting downward `24h` post-CPET1 in Cornell (`-0.961 SD`; `D2-POST` is `~24.5h`, `15–20 min` post-CPET2, not `48h` resting).
- **HC-trained organ aging clocks:** `0/9` organs show accelerated proteomic aging in Classic ME/CFS (`N = 272`, organismal `-0.37 y, TOST ±1.5 y p = 0.0079`) or UK Olink Pure LC (`N = 101`, Ridge `+0.19 y`, ElasticNet `-1.39 y`).

## Data Access & Usage

Controlled-access data are not redistributed. Obtain authorized files from **mapMECFS** (NIH/NINDS `U24NS105535`, RTI International), **Hoel et al. 2021/2026**, **Liew et al. 2025** (`Zenodo 14772494`), **BioMapAI**, **Metabolomics Workbench** (`ST002000–ST002003`, `ST000450`), **Appelman et al. 2024**, and **GTEx v8 / HPA**.

```bash
python reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw --atlas-dir /path/to/gtex_and_hpa
```
