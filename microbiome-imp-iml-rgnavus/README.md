# Gut Microbiome, Microbial Histidine (`ImP` vs `ImL`), Indolelactate (`ILA`), and Confound Audits

> **Research use only — not clinical advice:** Observational, hypothesis-generating microbiome, metabolomics, and genetic analyses for research, not medical advice or treatment guidance.

**Status:** **Consistent pattern** | **Kind of evidence:** Observational stool metagenomics, plasma metabolomics, cross-site classifiers, and genetic summary statistics | **Sample sizes on this page:** Four US plasma cohorts (Utah, Cornell, Germain 2020/2018), Bergen serum, NIH CSF, and public GWAS summary data | **Seen in a second dataset in this repository:** Yes (across US plasma cohorts and Bergen serum for ImL, ILA, stool richness, and R. gnavus; genetic cause not established)  
**Verdict summary (Consistent pattern):** Observational replication of undetermined origin — lower `ImL`/`ILA`, lower stool richness, and higher *R. gnavus* reproduce across US cohorts, while causal genetics is largely underpowered/null and medication, gut-symptom, and clinic-overlap confounding remain unresolved.

Access: Controlled-access + Public (`mapMECFS`, `BioMapAI`, `Guo 2023`, `ST002000–ST002003`, `ST004940`/`ST004941`, `Hoel 2021`, `Zenodo 21302834`, plus public GWAS in [DETAILS.md](DETAILS.md)).

## Summary

We audited gut microbiome and microbial blood-metabolite shifts in ME/CFS across US and European cohorts alongside human genetics. Lower blood imidazole lactate, lower indolelactate, lower stool species richness, and higher *Ruminococcus gnavus* reproduce across US cohorts, though *R. gnavus* was reported earlier (including in Columbia) and partly reflects lower richness. Human genetics finds no replicated risk at 16 gut-barrier genes and excludes large causal effects for imidazole lactate and indolelactate, while most bacteria lack strong genetic instruments and irritable bowel syndrome shows shared liability in both directions. Cross-site classifier accuracy drops once an overlapping Utah clinic is removed, medicines and gut symptoms classify nearly as well as bacteria, and disability scaling remains unresolved.

## Main findings

Across four US plasma cohorts (`Utah`, `Cornell`, `Germain 2020/2018`), imidazole lactate (`ImL`, -0.46 SD, q = 0.002; Bergen p = 7.8e-4; NIH CSF -0.78) and indolelactate (`ILA`, -0.32; Bergen p = 1.9e-5) are lower, while imidazole propionate (`ImP`, +0.29, q = 0.11; Bergen p = 0.86) is suggestively higher. In Cornell exercise plasma, `ImP` drives 93.8% of 24-hour movement while `ImL` stays stable (`ICC` 0.85–0.92). Adjusting `ImP` for a yes/no gut-symptom item (n = 205) shrinks it to -0.03, but the attenuation interval (29% to >500%) cannot separate confounding from illness. Patient disability slopes (n = 178: `ImP` -0.12, `ImL` +0.18 [+0.03, +0.34], `ILA` +0.03; detectable slope 0.22) remain undecided.

| Axis | Causal genetics (zero-UKB) | Observational shift | Confound & power caveat |
|---|---|---|---|
| Host barrier (16 loci) | 0/16 replicated (`FUT2` OR 0.992) | Germline variants | `ABO` tracks fibromyalgia (p = 3.1e-5), null in ME |
| IBS & stool frequency | Strict GWS weak (MDE 1.81); 1e-5 positive both ways | Comorbid GI burden | `MVMR M2` (+FM) OR 1.21–1.22 (p = 0.034–0.046); shared liability |
| Plasma `ImL`, `ILA`, `ImP` | Tight nulls only for `ImL` (1.05) & `ILA` (0.86–1.05) | `ImL` -0.46, `ILA` -0.32, `ImP` +0.29 | `ImP` shrinks on gut symptoms; disability slopes undecided |
| Richness, *R. gnavus*, butyrate | 9/42 taxa GWS (8 on 1 SNP); richness & *F. plautii* untested | Richness -0.48; *R. gnavus* +0.61 -> +0.44 | Credit Nagy-Szakal 2017 & Guo 2023; +0.50 All190, +0.38 IBS- |
| Species classifier transfer | Not applicable | Utah -> non-Utah Columbia 0.69 [0.59, 0.78] | Overlapping SLC clinic 0.94 (p = 0.0002); meds+IBS alone 0.80 |
| `COMP_asrABC` & NIH phages | 0/15 host `H2S`-detox GWAS | `asrABC` +0.60/+0.59; phages -1.11 | 0/18 host sulfur & null paired muscle; systemic `H2S` unsupported |

In stool metagenomics, *Ruminococcus gnavus* (reported by Nagy-Szakal 2017 and Guo 2023, whose data are our Columbia cohort; Utah is the new test) drops from +0.61 to +0.44 SD after richness adjustment (6th of 298 species), stays elevated in `Columbia_Guo_All190` (+0.50, p = 0.004) and IBS-negative patients (+0.38, p = 0.0049, matching richness -0.40), while butyrate producers (*F. prausnitzii*, *E. rectale*, *A. hallii*) weaken under full adjustment (p = 0.10–0.18). Human genetics yields 0 of 16 barrier hits, tight forward-MR nulls only for `ImL`/`ILA`, and 0 false-discovery-rate (FDR) taxa — though only 9 of 42 taxa had strict instruments in `CFS2_META` (8 on one SNP; 73 filled rows) and richness and *F. plautii* were untested. Relaxed IBS instruments are positive both ways, leaving direction unresolved.

## What holds up and limits

Cross-site transfer depends on clinic overlap and medications: a Utah model scores 0.94 in Columbia's overlapping Salt Lake City clinic vs 0.69 in its other four clinics (p = 0.0002; BioMapAI 2025 reported 0.72 to Guo and 0.77 to Raijmakers), and medicines plus IBS alone reach 0.80. `EU_Raijmakers` was excluded after perfect separation (1.000), though US models score 0.71–0.75 on it. Sulfite reductase (`asrABC`) rises in both cohorts (+0.50/+0.58 richness-adjusted) without host-sulfur or muscle coupling, *A. caccae* rises mainly in Columbia, and run order was verifiable only in Columbia 2022 plasma (balanced; unrecorded in Metabolon tables, where Cornell is group-sorted). Japanese matched feces (`ST004941`, 15 vs 15) give 0 of 28 FDR hits; for serum (`ST004940`, 28 vs 10), storage time differs by three years (2020 vs 2023), separate analytical runs are not stated, and medication covariates are absent — ask depositors before publishing. A second internal statistical check re-derived the group-level stool/metabolite contrasts and key MR bounds; the NIH stool cohort (`asrABC`/phages) and classifier runs were not externally re-run.

## Open questions and next checks

1. What diet, medication, or host factor explains these reproducible case-control differences of undetermined origin when run order and prescriptions are tracked?
2. Do `ImL` and `ILA` track physical function in larger actigraphy-controlled cohorts?
3. Can `ST004940` depositors clarify 2020/2023 batching and share age, sex, and SSRI covariates?

## Reproduce

Obtain controlled-access files in [DETAILS.md](DETAILS.md) (runtime 1–3 min). `reproduce.py` runs `ImP`/`ImL`/`ILA`, Cornell 24h kinetics, baseline *R. gnavus*, and Utah oral-gut `ImP`; it omits classifier, purging, `asrABC`, phages, `speE`, *A. hallii*, MR, and slope code (see [DETAILS.md](DETAILS.md)).

```bash
python reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
```
