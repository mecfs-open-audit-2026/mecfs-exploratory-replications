# Microbial Histidine (`ImP` vs. `ImL`), Indolelactate (`ILA`), and `Ruminococcus gnavus`

Cross-cohort replication and kinetic separation from raw plasma metabolomics and stool shotgun metagenomics across US and European ME/CFS cohorts. Prior studies have reported *R. gnavus* elevation and lower indolelactate in ME/CFS; this script tests cross-cohort replication under uniform covariates and separates dynamic 24-hour post-CPET imidazole propionate (`ImP`) movement from trait-stable imidazole lactate (`ImL`).

## Live-Verified Findings

- **Separate `ImP` and `ImL` reporting (no universal cross-lab cutoff):** Across four US HD4 plasma cohorts (`Utah`, `Cornell`, `Germain 2020`, `Germain 2018`), `ImP` is elevated (`M4 +0.289 SD, p = 7.85e-3`; med-free `+0.388 SD, p = 2.31e-3, 4/4 ++++`) and `ImL` is reduced (`M4 -0.463 SD, p = 2.71e-5`; med-free `-0.476 SD, p = 1.28e-4, 4/4 ----`). In Bergen (**Hoel et al. 2021**, `N = 118`), **`ImL` replicates (`FC = 0.743, q = 0.011`)** while `ImP` is null (`FC = 1.118, p = 0.861`). Unrecalibrated pooling degrades discrimination (`AUROC 0.626` within-site vs `0.584` pooled).
- **Dynamic vs. chronic kinetic split:** In Cornell 4-TP plasma (`N = 94`; `D2-POST` is `~24.5h`, `15–20 min` post-CPET2, not `48h` resting), `ImP` accounts for `93.8%` of repeatable 24h movement (`95.5%` excluding the top-1 extreme shift outlier, `N = 93`), whereas `ImL` behaves as a stable trait (`24h ICC = 0.915`; Utah `2-yr ICC = 0.852` vs `ImP 0.440`).
- **`R. gnavus` replication and PPI-free oral-gut → `ImP`:** Across four shotgun cohorts (`N = 553`), CLR `R. gnavus` replicates (`M3 +0.539 SD, p = 8.09e-8, I² = 0%, 4/4` LOCO `max p = 1.22e-5`; med-free `+0.557 SD, p = 1.60e-3`). In paired Utah stool–plasma (`N = 173`), PPIs inflate *S. parasanguinis* (`+1.300 SD, p = 6.33e-5`), yet `OralGut_Core5Z` (*S. salivarius*, *S. parasanguinis*, *V. parvula*) still predicts `ImP` strictly PPI-free (`N = 163, b = +0.260, p = 6.54e-4`).
- **Indolelactate (`ILA`) cross-cohort replication:** Reduced across `6/6` US plasma cohorts (`N = 688, M4 -0.318 SD, p = 5.73e-5, I² = 0%`) and Bergen (`FC = 0.821, q = 0.00074`).

## Data Access & Usage

Controlled-access data are not redistributed. Obtain authorized files from **mapMECFS** (NIH/NINDS `U24NS105535`, RTI International: Germain/Hanson Cornell, Germain 2018/2020, Che/Lipkin Columbia), **BioMapAI / Bateman Horne** (Xiong et al. 2023/2025), **Guo et al. 2023**, **Metabolomics Workbench** (`ST002000–ST002003`), **Hoel et al. 2021** (`s262.xlsx`), and **Zenodo 21302834** (NIH shotgun).

```bash
python reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
```
