# Randomized Human Perturbations and Confound Audits

Standalone **Tier A (100% public data)** reproduction suite for six randomized or prospective human perturbation checks relevant to ME/CFS mechanistic hypotheses. No controlled-access matrices, participant identifiers, or hardcoded result tables are included.

## Quick start

```bash
# Run small/medium checks that support direct public download
python reproduce.py --check rituxme --data-dir ./tmp_data --download
python reproduce.py --check siltuximab --data-dir ./tmp_data --download
python reproduce.py --check imatinib --data-dir ./tmp_data --download
python reproduce.py --check iron --data-dir ./tmp_data --download

# Run all checks with explicit paths to locally obtained public files
python reproduce.py --check all \
  --thalamus-dir /path/to/thalamus_public \
  --siltuximab-file /path/to/source.xlsx \
  --covacta-file /path/to/mmc2.csv \
  --iga-igm-file /path/to/Table_1.xlsx \
  --rituxme-file /path/to/longterm.xlsx \
  --bc007-file /path/to/mmc2.docx \
  --imatinib-file /path/to/41467_2024_44986_MOESM6_ESM.xlsx \
  --iron-dir /path/to/iron_public
```

Large archives are not downloaded automatically:
- **thalamus**: OSF `dataset1_connectivity.pkl` (~166 MB) and `dataset2/3/4_connectivity.pkl` (~41–59 MB each) from [Wen et al., OSF ayj72](https://osf.io/ayj72/), plus Brainnetome-246 time series from the [eye-state study](https://link.springer.com/article/10.1186/s40708-026-00305-1).
- **bc007**: `mmc2.docx` (~1.4 MB) supplement from [reCOVer, eClinicalMedicine 2025](https://doi.org/10.1016/j.eclinm.2025.103358) (publisher download).
- **Optional Bergen pilot (`--iga-igm-file`)**: `Table_1.xlsx` from [Frontiers in Medicine 2025](https://doi.org/10.3389/fmed.2025.1607353).

## Sub-checks and reproduced public results

| Sub-check | Primary public source / DOI | Key reproduced findings |
|---|---|---|
| `thalamus` | [Wen et al., Nat Commun 2026](https://www.nature.com/articles/s41467-026-75661-x) ([OSF ayj72](https://osf.io/ayj72/)); [Stockholm crossover](https://www.nature.com/articles/s41598-017-09744-7); [eye-state fMRI](https://link.springer.com/article/10.1186/s40708-026-00305-1) | **Stockholm randomized sleep restriction (`n=78`):** thalamo-sensorimotor `-0.0359 [-0.0598, -0.0120]`, visual `-0.0162 [-0.0341, +0.0018]`, joint `-0.0260 [-0.0455, -0.0065]` (97.5% CI). **Wen D1 randomized sleep deprivation (`n=151`):** morning sensorimotor diff `-0.0474 [-0.0771, -0.0176]`, recovery change `+0.0413 [+0.0153, +0.0673]`, next morning `-0.0091 [-0.0366, +0.0183]`. **Eyes open minus closed (`n=131`, noGSR):** bilateral motor `+0.0161 [+0.0046, +0.0276]`, visual `+0.0284 [+0.0155, +0.0414]`, joint `+0.0223 [+0.0109, +0.0336]`. |
| `siltuximab` | [Pierson et al., iMCD siltuximab RCT](https://pmc.ncbi.nlm.nih.gov/articles/PMC9700691/) ([Zenodo 7010937](https://zenodo.org/records/7010937)); [COVACTA](https://pmc.ncbi.nlm.nih.gov/articles/PMC10470387/); [Bergen pilot](https://doi.org/10.3389/fmed.2025.1607353) | **Day 8 baseline-adjusted ANCOVA (`48` drug vs `23` placebo, log₂, HC3 SE):** `HRG (4996-66)` `+0.3415 [+0.2100, +0.4730]` (`p=2.12e-6`), `CD27 (5412-53)` `+0.1803 [+0.0792, +0.2814]`, `MAP2K4 (5242-37)` `+0.3429 [+0.1507, +0.5352]`, equal-weight 3-assay mean `+0.2889 [+0.1705, +0.4074]`, `ALB_soma` `+0.2142 [+0.1113, +0.3172]`, albumin-subtracted mean `+0.0337 [-0.1010, +0.1684]`, `SAA1` `-2.2409`, `CRP` `-28.32`. Joint equal-shift `F(2,66)=10.877`, `p=8.26e-5`. **Day 64 (`48` vs `20`):** `HRG` `+0.2568`, `CD27` `+0.1215`, `MAP2K4` `+0.4144`, albumin-subtracted `+0.0088 [-0.1403, +0.1579]`. **Cycle-4 clinical immunoglobulins (`n=68` pairs: `46` drug vs `22` placebo, baseline + steroid adjusted, HC3 SE):** **`IgA/IgM` ratio `0.815 [0.724, 0.917]` (`-18.5% [8.3%, 27.6%]` lower vs placebo, `p=0.00098`)**, `IgA` `0.674 [0.590, 0.770]`, `IgM` `0.857 [0.757, 0.971]`, `GeomMean(IgA,IgM)` `0.773 [0.691, 0.864]`, `IgG (n=71)` `0.713 [0.620, 0.821]` — showing randomized IL-6 blockade reproduces the same preferential `IgA > IgM` fall seen in Bergen's open daratumumab pilot. **COVACTA-down unweighted overlap (`k=13` assays):** day 8 `-14.3% [-19.3%, -8.9%]`, day 64 `-16.4% [-22.1%, -10.2%]`. **Bergen 10-person pilot (`Table_1.xlsx`):** IgA fell proportionally more than IgM at `48/49` paired post-baseline visits; wk4 loss Spearman `r` vs wk0→wk32 DSQ-SF improvement: `IgA=+0.77`, `IgM=+0.68`, `combined=+0.63`, `IgA-IgM=-0.23`. |
| `rituxme` | [RituxME 6-year follow-up, PLOS ONE](https://doi.org/10.1371/journal.pone.0307484.s004) (Trial 1, `n=112`: `58` active, `54` placebo) | **Washout (`m18→y6`):** PF loss SD `20.90` active vs `17.48` placebo (var diff `+131.2 [-130.1, +405.0]` vs `+400` pred); `Cov(steps_k, PF_loss)` `+1.642` vs `+5.874` (diff `-4.231 [-17.724, +8.785]` vs `+24` pred). **Counterfactual variance (`M = (ΔPF/20 + Δsteps/1200)/2`):** mean diff `-0.215 [-0.734, +0.261]`; SD `1.038` active vs `1.595` placebo (indep pred `1.882`, gap `-0.844 [-1.393, -0.343]`); upper correlation bound `r(R, placebo) ≤ -0.759 [-0.899, -0.411]` for `SD(R) ≥ 1`. Missingness sensitivity (`58/75` active obs): `k=3.33` SD ratio or `|h|=3.75` mean shift. Omitting Center 1 (`n=86`): var diff `+0.092`, `r_max=-0.433`. |
| `bc007` | [reCOVer RCT, eClinicalMedicine 2025](https://doi.org/10.1016/j.eclinm.2025.103358) (`mmc2.docx`, `n=30`) | `16/30` lost both measured GPCR-autoAb signals by day 7 (`V5`) and `16/16` remained negative at day 28 (`V7`). In the **saline-first** early-loss subgroup (`n=9`), FSS changed `6.32 → 6.47` (`5` ranks worse, `4` tied) vs `6.33 → 5.98` in retained (`n=7`). At day 28, **`9/9`** had FSS `≥ 5.67/7` (min `5.67`; at most `2/9` could have improved `≥ 0.5` under any pairing) and **`8/9`** had Bell `≤ 40/100` (exact 95% CI `51.8%–99.7%`). |
| `imatinib` | [CounterCOVID, Nat Commun 2024](https://doi.org/10.1038/s41467-024-44986-w) (`PMC10811341` `MOESM6_ESM.xlsx`) | `480` passing samples (`318` participants, `249` admission, `231` day 2–3, `162` pairs). `log₂(CD248/ANTXR2)` (`15491-20` / `15559-5`) shifted `-0.2025 [-0.3653, -0.0397]` (`p=0.015`, `n=231`) with imatinib vs placebo (`-0.0914 [-0.2193, +0.0366]`, `p=0.161` baseline-adjusted in `162` pairs). Adjusted logistic ORs per admission SD of `log₂(CD248/ANTXR2)`: day-9 adverse (`98/231`) `OR=2.59 [1.90, 3.52]`, `p=1.42e-9`; day-28 adverse (`49/231`) `OR=1.96 [1.42, 2.69]`, `p=3.87e-5`. |
| `iron` | ClinicalTrials.gov API v2 (`NCT02876835`, `NCT02879305`, `NCT03029208`, `NCT02021318`, `NCT02278341`, `NCT02273726`); [EFFECT-KTx, PMC13571158](https://pubmed.ncbi.nlm.nih.gov/42733564/) (`mmc3.pdf`) | **Six active-comparator HIF-PHI vs ESA trials (`9,343` enrolled, `VT` denom `6,473`):** pooled `Hb` `+0.15 [+0.11, +0.18] g/dL`, `VT` `-0.33 [-0.71, +0.05]`, `PF` `+0.01 [-0.39, +0.41]` (approx 0–100). **EFFECT-KTx IV iron vs placebo (week 24):** ferritin ratio `12.47 [10.46, 14.84]`, TSAT `+17.4 [+14.1, +20.7] pp`, Hb `+1.1 [+0.8, +1.5] g/dL`, CIS fatigue `-0.03 [-0.30, +0.23] SD` (`-0.80 [-7.20, +5.60]`), 6MWT `+9.00 [-10.00, +28.00] m`. |

## Omitted / Tier B sub-analyses

- **Siltuximab CycloME unit scaling**: Scaling the 3-protein siltuximab shift into Bergen CycloME responder-vs-nonresponder units requires clinical responder weights from the 35-person CycloME subset, which are not in the public summary sheets; only unweighted public Zenodo `7010937` contrasts are computed here.
- **CounterCOVID frozen 1,188-assay ME/CFS profile**: Projecting the 1,188-assay ME/CFS direction onto CounterCOVID requires controlled-access Cornell/Columbia matrices (Tier B) and is omitted from Tier A. Only the public `log₂(CD248/ANTXR2)` ratio is computed here. Note also that `OR=2.59` above is per admission SD (multiplying the log-odds by follow-up SD / admission SD yields the per-follow-up-SD scaling reported elsewhere).

## Honest limitations

- None of the randomized perturbations tested here is an ME/CFS treatment trial proving clinical efficacy. They test specific *mechanistic explanations* (acute sleep loss, IL-6-reversible plasma shifts, uncorrelated temporary RituxME responses, GPCR-autoAb clearance, acute respiratory stress, and anemia/iron correction).
- **thalamus**: Acute sleep loss in healthy young adults does not capture chronic sleep disruption, eye closure, or altered arousal in ME/CFS. Chai and PDC datasets have fixed-order/label caveats.
- **siltuximab**: Idiopathic multicentric Castleman disease is an IL-6-driven systemic inflammatory disease; albumin rose alongside the 3 nominated assays, eliminating most of the excess shift on an albumin-subtracted scale.
- **rituxme**: Only `112/151` efficacy-cohort participants returned at year 6; one hospital drives the negative variance difference, and the `r(R, placebo)` bound is mathematically coupled because the unobserved placebo outcome enters both sides.
- **bc007**: AutoAb-loss subgroups are observational within the saline arm; baseline vitality and regression-to-the-mean remain possible confounders. Raw embedded scatter coordinates are verified against published table means/SDs (`<0.0051` tolerance).
- **iron**: CKD and kidney-transplant populations did not measure ME/CFS or delayed post-exertional malaise. HIF-PHI vs ESA trials were open-label and vary in vitality scale reporting (US norm vs 0–100) and reported denominator definitions.
