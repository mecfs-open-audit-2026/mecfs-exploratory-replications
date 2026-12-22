# Technical Details: Sub-Gene Complement `C4d / C4_gamma` Ratios Across Public PRIDE Cohorts

This companion file provides the complete statistical tables, acquisition-period sensitivity checks, Oslo `PXD072203` reconstruction audit, six full-cohort artifact refutations, and exploratory translational context summarized in [README.md](README.md). Research use only; not clinical advice. Zero raw participant or sample identifiers appear here.

---

## 1. Anchor Cohort 1: `PXD065439` Protein G-Captured Serum IgG / Immune-Complex Eluates (Liu et al. 2026)

**Primary source:** Liu et al., *Brain, Behavior, & Immunity - Health* (2026), DOI `10.1016/j.bbih.2026.101187` (Charité, `N = 106` total runs; serum IgG and co-purified immune-complex proteins captured on Protein G beads and eluted).

### 1.1 Acquisition-Period Breakdown & Sensitivity Ladder (`SharedOnly_C4d_vs_gamma`)

All 11 of 11 `>= 50%`-observed `C4d` peptides are 100% identical between `C4A` (`P0C0L4`) and `C4B` (`P0C0L5`), with 0 `C4A`-specific peptides and 9 overlapping zero known SNPs. Total gene-level `C4` is flat (p = 0.109), and the `C4A / C4B` isotype ratio inside `C4d` is null (10,000-permutation p = 0.468).

- **Period A — Early-3 Interleaved Batches (`1336`, `1367`, `1480`; `n = 35`: 17 ME/CFS vs 18 HC):** Zero injection-order confounding (`|r_inj| <= 0.05`, pooled `r_inj = +0.012, p = 0.945`). Negative in 3 of 3 batches (-0.115, -0.806, -0.370).
  - `Batch-FE`: **-0.432** (95% CI -0.76 to -0.11, OLS p = 0.0110, 10,000 stratified permutation p = 0.0105). Without batch `1367`, the estimate is -0.24 (p = 0.12).
  - `Sub-Batch-Date FE`: p = 0.0081; `Full-Adj`: p = 0.0159.
  - Zero-SNP subset (`n = 9` peptides): 10,000-perm p = 0.0072; `C4d_Nhalf [aa 957–1100]`: 10,000-perm p = 0.0051; uncentered linear-sum: 10,000-perm p = 0.0125; direct MS/MS-only (zero match-between-runs): 3 of 3 batches negative (`Sub-Batch-Date FE p = 0.0404`).
- **Period B — Batch `1481` ME/CFS vs HC (`n = 41`):** Strongly confounded by sequential injection order (`r_inj = +0.689`, HC drift opposite +0.309). After `date + inj_order` adjustment, `SharedOnly_C4d_vs_gamma` is **-0.307** (p = 0.0377), `CleanNoQNoM` is -0.364 (p = 0.0065), and `SharedOnly_C4d_vs_beta` is -0.312 (p = 0.0131). *Calibration caveat:* applying the exact Batch `1481` model to 44 arbitrary segment ratios from 17 other proteins produces p < 0.05 in 25% of tests rather than 5%, so Period A (the interleaved batches) is the primary unconfounded benchmark.
- **Two-Period IVW Meta (`Early-3 FE` + `Batch-1481 Date+Inj`, one study/lab):**
  - Primary `SharedOnly_C4d_vs_gamma`: **-0.362** (p = 0.0007); `CleanNoQNoM`: -0.393 (p = 8.08e-5); `SharedOnly_C4d_vs_beta`: -0.295 (p = 0.0010).
  - Strict zero-missed-cleavage (`MC == 0`) filter: **`SharedOnly_C4d_vs_gamma` = -0.404 (p = 2.76e-4)**; `CleanNoQNoM` = -0.433 (p = 6.41e-5); `C4d_vs_beta` = -0.349 (p = 6.58e-5).
  - Direct `MS/MS-only` (zero MBR): two-period meta -0.287 (p = 0.0115); 4-batch model -0.15 (p = 0.14).
- **All 4 Balanced Batches (`n = 76` ME/HC) & Comparator Limits:** Negative in 4 of 4 batches; `Batch-FE` -0.283 (10k perm p = 0.0031), `Sub-Batch-Date FE` -0.327 (p = 0.00088), `Batch + inj` p = 0.0041, MaxQuant 6-covariate `Full-Adj` -0.382 (p = 2.49e-4), and 10-covariate Comet+MQ `Full-Adj` -0.261 (p = 0.0138).
  - **PCS-CFS (`Batch 1481`, `n = 16 vs 21`):** Unadjusted -0.398 (10k perm p = 0.0016), **but PCS-CFS and injection order correlate at `r_inj = +0.882`**; the estimate barely moves when injection order is added (-0.35, 95% CI -0.84 to +0.13, p = 0.15), so PCS-CFS **cannot be separated from run order** and is not counted as independent support.
  - **Multiple Sclerosis comparator (`Batch 1493`, `n = 11`):** Mean +0.140 vs HC -0.001 (caveat: separate MS-only batch).

### 1.2 Denominator, Selection, and Total-Load Disaggregation in `PXD065439`

- **Denominator drives the ratio (altered `C4` domain ratio, cause unknown):** Normalized to IgG heavy chain, `C4d` itself is not lower (+0.12 log2, 95% CI -0.09 to +0.33), whereas `C4_gamma` (+0.40, 95% CI +0.14 to +0.67, p = 0.003) and `C4_beta` (+0.29, p = 0.013) are higher. The ratio falls as captured `C4` rises (`rho = -0.51` against beta per IgG), so an eluate peptide ratio cannot distinguish reduced Factor I proteolysis from preferential co-capture of intact or newly cleaved `C4`.
- **Multiple-testing disclosure:** `SharedOnly_C4d_vs_gamma` was the top of 20 domain ratios screened in `PXD065439` (FDR = 0.005 in the fully adjusted model, 0.15 unadjusted; family-wide permutation p = 0.037 across 16 `C3`/`C4` ratios).
- **Period divergence for total protein loads (`C3`, `CFB`, `C6/C8`):** Inside Early-3 interleaved batches (`n = 35`), total eluate `C3` (`+0.612, 10k perm p = 0.0016`), `CFB` (`+1.299, p = 0.0004`), and `MAC C6/C8` (`+1.045, p = 0.0163`) are higher across 3 of 3 batches, whereas inside Batch `1481` after `date + inj_order` adjustment, total `C3` (`-0.241, p = 0.31`), `CFB` (`-0.529, p = 0.12`), and `C6/C8B` do not replicate (only `C8A` stays positive, `+0.624, p = 0.060`).

---

## 2. Anchor Cohort 2 (`PXD036969`), Neat-Plasma Nulls (`N = 383`), & Oslo SEC-EV Non-Replication (`PXD072203`)

### 2.1 `PXD036969` (Austrian Long COVID Neat Plasma, `N = 39`: 13 LC, 13 Recovered, 13 Healthy across 2 Interleaved Blocks)

- **`ALEILQEEDLIDEDDIPVR` (`C4 aa 757–775`, immediately downstream of `R756|A757`):** Ranked #1 of 895 peptide residuals (`b_unadj = -0.414, p = 7.38e-11`; `b_adj = -0.416, p = 1.41e-5, q = 0.0078`).
  - `ALEILQ_vs_SharedBeta`: -0.364 (p = 1.10e-8), `Full-Adj` -0.333 (p = 0.00125), strict `MC == 0` -0.341 (p = 4.33e-5); replicates in Block 1 (p = 2.59e-4) and Block 2 (p = 2.27e-4), vs both Healthy (p = 3.55e-8) and Recovered (p = 1.88e-5).
  - `ALEILQ_vs_SharedGamma`: -0.406 (p = 5.14e-6), `Full-Adj` -0.352 (p = 0.0163), zero control injection drift (`rho = -0.019, p = 0.927`).
  - Direct `evidence.txt` MS/MS-only (zero MBR): `diff = -0.318` (Welch p = 0.000160), concordant across Charge +2 (p = 3.94e-5 vs HC, 0.014 vs Rec) and Charge +3 (p = 0.0029 vs HC, 0.0032 vs Rec).
- **`C3_C3a_vs_beta`:** Lower in both blocks (`b_unadj = -0.595, p = 6.54e-6`; `b_adj = -0.418, p = 0.0499`; Block 1 p = 0.0024, Block 2 p = 0.0124; controls-only drift `rho = +0.002, p = 0.991`), consistent in direction with SomaScan `C3a`/`C4a` reductions in Zurich 6M Long COVID (p = 0.0080), Cornell ME/CFS (p = 0.0228), and Bergen (`C4a/C4b` p = 0.0055).
- **`PXD065439` `ALEILQ` period caveat:** Across all 4 balanced batches of `PXD065439`, `ALEILQ_vs_SharedGamma` reaches 10k perm p = 0.0016 (`Full-Adj` p = 0.0103), driven by Batch `1481` (`date + inj` `-0.640, p = 2.18e-4`, opposite HC drift +0.648, `MS/MS-only` p = 0.023). Inside Early-3 interleaved batches alone (`n = 25` detected), `ALEILQ_vs_SharedGamma` is non-significant (`-0.210, p = 0.188`) and `ALEILQ_vs_SharedBeta` is flat (`-0.004, p = 0.984`).

### 2.2 Neat Plasma Across 4 Post-COVID / Long COVID Cohorts (`N = 383`)

All four bulk neat-plasma cohorts are post-COVID / Long COVID cohorts (not pre-pandemic ME/CFS): `PXD066724` (Canada Mar 2026 interleaved LC vs Convalescent, `n = 115`: `SharedOnly_C4d_vs_gamma = +0.015, p = 0.745`), `PXD061113` (Beijing Mar 2025 6m–3y post-COVID, `N = 174`: `+0.033, p = 0.411`), `PXD036969`, and `PXD050202`.
- **`SharedOnly_C4d_vs_gamma` across 4 neat-plasma cohorts (`N = 383`):** IVW `FE = +0.0187, SE = 0.0284, p = 0.512, I² = 0.0%, P_het = 0.757`.
- **`SharedOnly_C4d_vs_beta` across 4 neat-plasma cohorts:** `FE = +0.0085, p = 0.756, I² = 0.0%`.
- Pooling `PXD065439` Protein G eluates with the 4 neat-plasma cohorts produces sharp cross-compartment heterogeneity (`I² = 73.5%, P_het = 0.0102`) and a pooled null (`FE = -0.042, p = 0.265`).
- Non-anchor neat-plasma `ALEILQ_vs_SharedBeta` (`PXD050202 + PXD066724`, `N = 170`): `+0.0236 (p = 0.844, I² = 0.0%)`. Including both chronic anchors (4 cohorts): `FE = -0.2373 (p = 1.10e-4)`, `RE = -0.2099 (p = 0.034, I² = 53.5%)`.

### 2.3 Oslo SEC-EV Non-Replication & `PMC13312568` Audit (`PXD072203`, `N = 99` Pre-COVID ME/CFS)

Because `PXD072203` did not deposit a protein table, the analyzed protein and peptide matrices (475 protein groups, 5,677 peptides, 466,906 evidence rows, 85 `C4` peptides, 126 `C3` peptides; `ALEILQ` observed in 89.9% even at zero-MBR) were reconstructed from the deposited MaxQuant 2.4.3.0 binary files (verified consistent with the paper's stated Perseus pipeline).

- **Complement cleavage check (neither confirms nor excludes the eluate ratio):** `SharedOnly_C4d_vs_gamma` moves from -0.39 (95% CI -0.78 to +0.01, p = 0.054) to -0.27 (p = 0.21) after red-cell marker adjustment (-0.23, 95% CI -0.67 to +0.20, p = 0.29, 10k perm = 0.28 under full QC; `CleanNoQNoM` zero-MBR full QC: -0.073, 95% CI -0.64 to +0.49, p = 0.80)—so this vesicle dataset neither confirms nor excludes the Protein G eluate estimate (-0.362). `SharedOnly_C4d_vs_beta` (+0.075, 95% CI -0.14 to +0.29, p = 0.49; `MC == 0`: `-0.001, p = 0.99`; cross-compartment `PXD065439 + PXD072203` heterogeneity `I² = 85.5%, P_het = 0.0087`) and `ALEILQ_vs_SharedBeta` (+0.011, 95% CI -0.30 to +0.32, p = 0.95; zero-MBR `MC == 0`: `+0.037, p = 0.82`) are near zero. Pooling all 3 non-anchor external cohorts (`PXD050202 + PXD066724 + PXD072203`, `N = 259`) gives `ALEILQ_vs_SharedBeta = +0.0188 (p = 0.843, I² = 0.0%)`. Total EV complement (`C3`, `C4`, `C1q`, `MAC C5–C9`) and NETs/histones show no significant differences.
- **SEC-EV composition and `PMC13312568` protein audit:** 93.2% of MS1 intensity in `PXD072203` is bulk plasma/lipoprotein/coagulation/Ig/complement corona (23.2% lipoproteins, 22.8% coagulation/fibrinogen, 21.7% soluble plasma, 17.4% immunoglobulins, 8.0% complement; canonical EV markers `CD9/CD81/FLOT*/SDCBP/ANXA*` total 0.0052%). In the reconstructed protein matrix, haemoglobin subunits (`HBA1`/`HBB`/`HBD`) are the largest group differences on observed values (`d = -0.60` to -0.81, Welch p = 0.0002–0.004; `HBA1` and `HBD` pass Welch BH-FDR q = 0.034, though none passes the paper's rank test, as the paper's abstract states). Red-cell carry-over into the vesicle fraction is one possible explanation, but the deposit has no haemolysis index and cannot confirm or exclude it (adjusting haemoglobin subunits for a score built from haemoglobin subunits themselves would be circular). Of the 11 published proteins, 6 remain nominally different on observed values (`HBA1`, `HBB`, `HBD`, `F13A1`, `IGKV1-8`, `IGHV3-7`), 1 (`IGKV1-12`) differs in detection rate (27% vs 56%, Fisher p = 0.004; intensities among detected samples do not differ), 2 (`FGB`, `ITIH3`) reach p < 0.05 only after per-sample z-scoring of the imputed matrix, 1 (`AMBP`) is borderline across methods, and 1 (`IGLV3-15`) was not present in the reconstructed table.
- **Additional external specificity nulls:** Neither `SharedOnly_C4d_vs_gamma` nor `ALEILQ` shifts in `PXD067474` Lyme neuroborreliosis (`n = 117`) or viral meningitis (`n = 98`) vs normal CSF (`n = 101`, `N = 355` total, `Q_Alb`-adjusted p = 0.23–0.98), `PXD047623` paired exercise RCT DiD (`n = 21` pairs, p = 0.11–0.15), `PXD076216` severe vs mild/moderate ME/CFS CSF (`N = 31`, p = 0.27–0.34), or `PXD082795` VZV post-herpetic neuralgia exosomes (p = 0.928, block-injected).

---

## 3. Full-Cohort Artifact Audits & Negative Controls

| Audited Claim / Artifact | Quantitative Evidence | Verdict |
|---|---|---|
| `PXD050202` Australia SWATH naive `LC vs Healthy` (232 hits to q = 4.7e-15) | Live-verified by `reproduce.py`: across 707 Met-containing vs 2,970 non-Met peptides, both `LC vs Healthy` (`Welch t = +8.28, MW p = 2.38e-18`) and `Recovered vs Healthy` (`t = +7.61, p = 3.69e-17`) show unmodified-Met depletion in the separate Healthy biobank (storage oxidation invisible to a no-`[OxM]` library), while same-biobank `LC vs Recovered` is null (`p = 0.138`, gap 0.016 vs 0.198 log2). | Biobank storage artifact |
| Histone / chromatin CIC sequestration (`PXD065439`, `N = 106`) | Live-verified by `reproduce.py`: `ANY_CORE_HISTONE` trends lower (27.0% ME vs 41.0% HC, CMH p = 0.164), Histone H3 is lower (8.1% vs 25.6%, CMH p = 0.0338), `LYZ` is lower (18.9% vs 38.5%, p = 0.0328), and histones show no coupling to `SharedOnly_C4d_vs_gamma` (`rho = +0.086, p = 0.416`; 242 direct Comet histone PSMs `Full-Adj p = 0.214`). | Not supported |
| `iC3b des-Arg1303` (`DAPDHQELNLDVSLQLPS`, `N = 106` raw `.raw` files, 166.4 GB) | Initial `n = 6` pilot attenuated to null across all 106 Orbitrap `.raw` files: unbiased MS1 M0+M1 XIC (`desArg / intact`) is null (`ME Batch-FE +0.060, 10k perm p = 0.823, Full-Adj p = 0.722`; `PCS-CFS -0.530, p = 0.119`); 47% of early-batch ME PSMs came from late C18 wash-off (`RT >= 120 min`) + higher total C3; zero coupling to `SharedOnly_C4d_vs_gamma` (`rho = -0.113, p = 0.283`). | Not supported |
| `PXD065439` Batch `1481` sequential drift & `Apr 19–May 7` chymotryptic lot | Live-verified by `reproduce.py`: Batch `1481` injected HCs first and cases last (`r_inj = +0.689` ME, +0.882 PCS); across 1,246 semi-tryptic sites in the 106-file Comet re-search, all 11 naive `AllCFS_FE q < 0.05` hits (`A2M M\|V`, `TRFE M\|S`, `IGHG2 F\|L`) traced to an `Apr 19–May 7` digestion-lot shift (0/35 Early-3, 0/20 before Apr 19, 0/5 May 8; 0/1,246 survive `Full-Adj BH-FDR < 0.05`). | Technical digestion/order artifact |
| `PXD051939` acute MIS-C (`N = 196`) missed-cleavage surge | Acute-phase trypsin missed-cleavage surge (`t = +11.52, p = 2.31e-30`) creates an artificial -1.148 `C4d/gamma` drop that attenuates to null under strict `MC == 0` (p = 0.147; `C4d_vs_beta` p = 0.721), while fluid-phase `C3a/C3_beta` is elevated in 2 of 2 MIS-C cohorts (`PXD051939 +1.029, p = 0.0017`; `PXD025462 +0.232, p = 0.036`). | Missed-cleavage artifact |
| `PXD076216` severe ME/CFS CSF N/Q deamidation clock (`N = 31`) | Driven by site-level pseudoreplication across `n = 7` severe cases (naive p = 4.45e-6 to sample-perm p = 0.088) and unadjusted `Q_Alb` permeability (`+0.755 log2, p = 0.047`; `rho_deam = -0.515, p = 0.0031`). Adjusting for `Q_Alb` reduces `deam_CNS_mean` to -0.046 (10k perm p = 0.586) and `CNS - Plasma` gap to +0.001 (p = 0.990). | Confounded by `Q_Alb` & pseudoreplication |
| Germline complement cis-pQTL MR (52 assays) | Across `deCODE` + `UKB-PPP` cis-pQTLs into `DecodeME`, `MVP`, and `FinnGen R13 PVF`, 0 of 52 assays pass FDR < 0.05 (min Wald FDR = 0.207, IVW FDR = 0.109; `CFHR5` p = 0.38–0.98; `C1S/C3/CFB/CFD/C5` p = 0.16–0.93). | No germline genetic support found |

---

## 4. Exploratory Context: Complement Nodes & Next Assay Design (Not Clinical Advice)

Because neat plasma is null across 4 post-COVID cohorts (`N = 383`), Oslo SEC-EVs did not replicate (`N = 99`), and `PXD065439` is a single-cohort exploratory observation driven by higher `C4_gamma`/`C4_beta` in Protein G eluates, **independent replication in Protein G / Fc-capture immune complexes is required before any clinical trial design**.

- **Recommended next bench experiment:** An injection-interleaved, blinded targeted PRM/SRM LC-MS assay on freshly Protein G-captured serum immune complexes plus matched neat plasma from an independent ME/CFS, Long COVID, and autoimmune-control cohort (`N >= 60` per arm), quantifying heavy-isotope-labeled `C4A = C4B` zero-SNP `C4d` peptides (`VLSLAQEQVGGSPEK`, `GHLFLQTDQPIYNPGQR`, `GQIVSPEAVLQIEEK`) against shared `C4_gamma` (`EELVYELNPLDHR`), `C4_beta` (`VGDTLNLNLR`), IgG heavy chain, and `ALEILQEEDLIDEDDIPVR`, paired with erythrocyte `CR1` (`CD35`) and plasma `C4BP`/`CFI` cofactor activity.
- **Hypothesis-generating drug-target map (strictly contingent on independent replication; not clinical advice):**
  - `C1s` (`Sutimlimab`, approved for cold agglutinin disease): directly inhibits classical IgG/IgM cleavage of `C4` at `R756|A757` while preserving alternative-pathway defense.
  - `C1-INH` (`SERPING1`: `Berinert`, `Cinryze`, `Ruconest`, approved for HAE): endogenous classical/lectin/contact-pathway inhibitor.
  - `CFB` (`Iptacopan`, oral, approved for PNH/IgAN/C3G): dampens alternative-pathway amplification; note CIC `CFB` rose in Early-3 (`p = 0.0004`) but not in Batch `1481` or `PXD072203`. **`CFD` (`Danicopan`) was removed** after aptamer auditing showed `seq.13678.169` is cross-reactive (`r = 0.349`), 6-cohort clean `CFD` meta (`N = 453`) is null (`+0.031, p = 0.728`), and cis-pQTL MR trends opposite to Factor D inhibition.
  - `C3` / `C3b` (`Pegcetacoplan`, approved for PNH/GA): broad central convertase blockade carrying higher encapsulated-infection risk management requirements.

## 5. Script Output Manifest (`reproduce.py --out-dir ./results`)

- `pxd065439_complement_zero_drift_summary.tsv`: Early-3 interleaved, Batch `1481` date/injection, two-period IVW meta, 4-batch, PCS-CFS, and MS comparator statistics.
- `pxd065439_histone_net_refutation.tsv`: Core-histone and NET Cochran–Mantel–Haenszel tests.
- `pxd036969_complement_summary.tsv`: `ALEILQ`, `C3_C3a_vs_beta`, `C4d/gamma`, and `C4A/C4B` across blocks and controls.
- `pxd050202_met_oxidation_artifact.tsv` and `pxd050202_same_biobank_complement.tsv`: Biobank methionine-oxidation check (`p = 2.38e-18`) and same-biobank null.
- `pxd067474_neuroinfection_specificity.tsv`: `N = 355` Lyme/viral meningitis CSF `Q_Alb`-adjusted specificity check.
