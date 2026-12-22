# Exploratory Cross-Cohort ME/CFS Analyses, Perturbation Checks, and Negative Controls

> **Research use only — not clinical advice:** All analyses, biological hypotheses, and drug-target screens here are strictly exploratory and hypothesis-generating for scientific research and future trial design. No clinical treatment, screening protocol, or diagnostic test is established here.

This repository holds standalone Python scripts and cross-cohort summaries testing which biological hypotheses in myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) hold up across independent cohorts and which weaken or fail under basic controls. Every module has been cross-checked against independent re-derivations from the underlying datasets, with explicit evidence-strength labels separating replicated signals from exploratory leads. Pure forensic audits of published papers live in a separate public repository ([`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026)).

*Scope and transparency:* These analyses began as an AI-assisted systematic review across public and authorized ME/CFS datasets. Modules marked **Public** run directly from public deposits without credentials, whereas **mapMECFS + Public** modules require your own authorized copy of controlled-access cohorts; no controlled-access files or participant IDs are redistributed here, and all computational structure, splicing, or drug-screen outputs require wet-lab testing.

---

## What Holds Up Best (After Independent Re-Derivation)

1. **Common-variant risk is mostly non-coding, enriches near brain genes and medium spiny neurons, and shows no detectable sex difference.** Across five trans-Atlantic biobanks (26,871 health-record and 32,666 survey cases), common risk variants sit mostly outside coding exons (as for most complex traits), enrich in brain tissue and striatal medium spiny neurons as a class (first reported alongside `TSHZ3` by Maccallini in May 2026), and share autosomal effects across women and men (genetic correlation 1.01, 95% interval 0.74 to 1.28; 0.8 is not excluded). Key caveat: external health-record sign agreement is 21 of 29 for fibromyalgia-associated loci versus 43 of 87 (chance) for loci without fibromyalgia association, and 20 candidate splicing colocalizations at 16 loci are mostly sub-threshold (`ANKS1B` replicates in All of Us health records, p = 8.8e-5, not survey cases; `TSHZ3` reaches 1.9e-8 in survey meta-analysis vs 7.9e-6 in health records). Convergent non-coding leads include `TSHZ3` (`RUNX1/2` motif break lowering interneuron/microglial expression), `ANKS1B` (maintained by `BCL11B` in mouse striatal neurons), `UGP2` (shared astrocyte/muscle RNA signal with an `rs6742187` nuclear-receptor switch and astrocyte retinoic-acid activation, though NIH muscle exon-2 splicing is null), and `CSE1L` (converging across sequence models, myofibers, cell-free RNA, and muscle redox coupling).

2. **Rare coding-variant screens and 3D models narrow one suggestive gene (`FKTN`) while flagging active-site risks.** Across UK Biobank and NIH All of Us (504,840 health-record and 329,920 survey participants), no gene clears exome-wide significance (typical loss-of-function effects below odds ratio 4.4 to 5.0 cannot be excluded), and rare `FKTN` variants remain suggestive pending cardiac-adjusted replication (non-Ashkenazi rare variants and the Ashkenazi founder `c.1167dup` do not differ statistically, p = 0.11; homozygous `c.1167dup` causes Walker–Warburg syndrome). Three-seed computational structure models (`Boltz-2`) warn that citicoline docks in the `FKTN` active site, nominate `FAD` and `uridine` as candidate stabilizers for lab testing, and find no allosteric pocket on `UGP2`.

3. **Out-of-sample plasma checks separate `NOTCH3` from `MMP9`, while muscle, female hepcidin, and gut shifts hold in narrower form.** With corrected platelet probes (`PF4`/`PPBP`) across four ME/CFS aptamer cohorts (two serum, two plasma), `NOTCH3` averages lower (-0.39 SD) and replicates lower in UK Biobank Olink plasma (-0.27 SD, Beentjes 2025, 169 cases vs ~13,500 controls; not yet separated from general poor health due to UKB's health-rating filter). By contrast, `MMP9` and other neutrophil-granule proteins average lower in those four cohorts (mostly Bergen) but **are not lower in UK Biobank plasma (+0.09 SD)**. Hepcidin (`HAMP`) averages lower in women across those four cohorts (-0.52 SD, unreplicated externally and absent from UKB Olink; menopause interactions depend on one cohort and post-menopausal cohorts disagree). Within patients, `ANTXR2` tracks daily steps more closely than self-reported disability (within-patient physical-function slope shrinks 66% once steps are added). In muscle, Charlton & Wüst (2026) report 31% fewer capillaries per fibre (-21% sex-adjusted at overlapping steps), but conflicting 60-day bed-rest benchmarks (-3.6% vs ~-19%) and a 22% baseline control gap leave long-term inactivity open. Lower plasma/CSF imidazole lactate, lower indolelactate, higher methionine sulfoxide, lower stool richness, and higher *Ruminococcus gnavus* (Nagy-Szakal 2017; Guo 2023) are reproducible shifts of undetermined origin.

---

## What Public Genetics and Raw Data Argue Against

- **Pan-mitochondrial cell-nucleus genetics and a unified `UGP2`–`FKTN` matriglycan pathway:** None of 1,078 cell-nucleus mitochondrial genes (`MitoCarta 3.0`), 149 pathways, or blood mitochondrial DNA copy number shows genetic causality (`chrM` is absent from biobank files), and five data layers find no shared `UGP2`–`FKTN` matriglycan pathway (0 of 5).
- **Autoimmune-scale immune genetics and exertion-triggered viral or `HERV` reactivation:** About 0.6% of common-variant heritability lies in the chromosome 6 MHC (no `C4` effect above odds ratio 1.08), and immune open-chromatin and `OneK1K` tests exclude autoimmune-scale enrichment (10–46× in lupus, arthritis, psoriasis) while leaving modest enrichment (~2–3×) open. Across 111 paired two-day exercise RNA-seq runs, zero strict reads map to `EBV`, `HHV-6A`, enteroviruses, or `SARS-CoV-2`, with zero `HERV` hits and zero whole-blood splicing hits across 139,416 tests, matching five late-2026 herpesvirus nucleic-acid studies.
- **Vascular, brainstem, exercise, thyroid, cortisol, and gut genetic causes:** Genetic tests find no causal evidence from blood-brain barrier/pericyte cells, white-matter lesions, perivascular spaces, retinal traits, brainstem/sensory-ganglion atlases (`Siletti 461` also misses control traits), `GDF15`, lean mass, heart rate, creatine kinase, `TSH`, `fT3:fT4` ratio, or `FUT2`/`LCT`/`ABO` (accelerometer activity, free `T3`, morning cortisol, moderate iron effects, and most gut taxa remain underpowered or uninformative; acquired low-`T3` states were not tested). Linearly subtracting fibromyalgia, depression, and UKB education (`Loh 2018`, `GCST90029013`) leaves ~32%–37% of ME/CFS heritability and removes raw correlations with migraine, irritable bowel, heavy bleeding, endometriosis, and grip strength, showing shared liability without settling causal direction.
- **Accelerated aging, Protein G `C4d/gamma` generalization, and resting blood panels:** None of nine plasma organ clocks and none of five DNA methylation clocks shows accelerated aging (four chronological-age methylation clocks were powered only for shifts of five years or more in 75 saliva samples); the Protein G-captured IgG `C4d/gamma` ratio in `PXD065439` (higher gamma/beta, not lower `C4d`) does not generalize to post-COVID plasma or Oslo vesicles (`PXD072203`); and resting serotonin (no average shift across four cohorts; equivalence not shown in three SSRI-screened cohorts), 29 of 69 clotting proteins (uncorrected), mold panels, and chronic post-COVID lipids show no average shift from controls.

---

## Module Index

Each folder holds a plain-English `README.md`, a `DETAILS.md` with full tables and sensitivity checks (except appendix A1), and a standalone `reproduce.py`.

| # | Module | Access | Evidence Strength | Plain-English Summary |
|---:|---|---|---|---|
| 1 | [`striatal-eccentric-msn-genetics/`](striatal-eccentric-msn-genetics/) | Public | Replicated class; exploratory loci | Brain/MSN enrichment, sex-shared autosomes, sub-threshold splicing leads, `FKTN` rare variants/3D models, MHC/vascular/brainstem/mito/exercise bounds. |
| 2 | [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/) | Public | Null boundary (modest effects open) | Excludes autoimmune-scale immune chromatin enrichment (modest open), `OneK1K` and `VINE-seq` bounds, `HLA`/`C4A`, brain `mQTL` sharing. |
| 3 | [`ugp2-nt5c2-muscle-splicing/`](ugp2-nt5c2-muscle-splicing/) | Public | Exploratory lead (splicing unconfirmed) | Shared `UGP2` astrocyte/muscle RNA signal, `rs6742187` switch, astrocyte retinoic-acid activation, `CSE1L` myofibers, unconfirmed NIH splicing. |
| 4 | [`complement-c4d-cleavage-cic/`](complement-c4d-cleavage-cic/) | Public | Non-replicated single-study ratio | Protein G-captured IgG `C4d/gamma` ratio in `PXD065439` (higher gamma/beta, not lower `C4d`) not generalizing to post-COVID plasma or Oslo EVs. |
| 5 | [`muscle-biopsy-vs-bedrest/`](muscle-biopsy-vs-bedrest/) | Public | Mixed — inactivity unresolved | Published 31% fewer capillaries/fibre (Charlton & Wüst 2026), conflicting bed-rest benchmarks (-3.6% vs ~-19%), nominal NIH endothelial RNA, `CSE1L`. |
| 6 | [`randomized-human-perturbations/`](randomized-human-perturbations/) | Public | Methodological benchmark | Human perturbation checks: healthy sleep loss, `RituxME`, rovunaptabin, siltuximab, imatinib, CKD anemia drugs, IV iron, astrocyte `ATRA`, `PreVitaCOV`. |
| 7 | [`dynamic-cpet-and-csf/`](dynamic-cpet-and-csf/) | Public + mapMECFS | Mixed — large-effect nulls | Long-COVID post-exertion `SDH` stain (-0.80 SD, nominal) and 1-wk plasma `FAICAR`, 111-run splicing/viral/`HERV` nulls, B/T-cell re-tests, `ST003178`. |
| 8 | [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | Public | Partitioned; candidate nulls | About one third of DecodeME heritability (32%–37%) not linearly predicted by fibromyalgia, depression, and UKB education (`Loh 2018`); candidate nulls. |
| 9 | [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | mapMECFS + Public | Mixed (`NOTCH3` yes; `MMP9` fails UKB) | Corrected platelet probes: `NOTCH3` replicates lower in UKB plasma, `MMP9` does not; unreplicated female hepcidin (-0.52 SD), `ANTXR2`, thyroid, clocks. |
| 10 | [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | mapMECFS + Public | Reproducible shifts; origin open | Lower `ImL`/`ILA`, higher `MetSO`, lower richness, higher *R. gnavus* (Nagy-Szakal 2017/Guo 2023); clinic-overlap caveat; weak taxon MR. |
| 11 | [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | mapMECFS + Public | Null checks (29/69 clotting equiv.) | No average serotonin shift (SSRI-screened equiv. p = 0.08), 29/69 clotting equiv. (uncorrected), `PRCP`/`IL13`, blood `MetSO`, `ST004940` 3-yr note. |
| 12 | [`immune-complexes-and-genetics/`](immune-complexes-and-genetics/) | Public | Exploratory re-analysis & lookups | Re-analysis of Liu 2026 (`FCN3` nominal in ME/CFS; `IGLV2-11` null in ME/CFS), `HLA-DRB1*15:01` non-association, genetic sleep-slope contrast, `KMO`. |
| 13 | [`trial-and-wearable-engineering/`](trial-and-wearable-engineering/) | Public | Engineering & simulation checks | 28-day log-step variance ratio (2.66, CI 1.1–6.0, n = 27), pacing simulations, two-arm power, `ANTXR2` step-covariate rationale, OpenFDA checks. |
| A1 | [`pem-bistability-theory/`](pem-bistability-theory/) | Public (Appendix) | Mathematical appendix (no human data) | Self-contained differential-equation model showing how periodic daily load can yield bistability even when full rest has one healthy equilibrium. |

---

## Reproducibility and Data Access

Summaries separate independent labs, countries, and matrices (serum vs plasma) and deduplicate overlapping deposits (`PAD000026` and Bergen `hoel_mmc2.xlsx` match across 79 × 7,326 entries and are counted once). Full cohort tables, DOIs, and script coverage notes live inside each module's `README.md` and `DETAILS.md`.

```bash
pip install -r requirements.txt

# Public modules (zero credentials; see each module README for optional flags):
python striatal-eccentric-msn-genetics/reproduce.py
python dynamic-cpet-and-csf/reproduce.py --public-only --cache-dir ./cache
python ugp2-nt5c2-muscle-splicing/reproduce.py --download
python complement-c4d-cleavage-cic/reproduce.py --cache-dir ./cache --out-dir ./results
python muscle-biopsy-vs-bedrest/reproduce.py --download
python randomized-human-perturbations/reproduce.py --check rituxme --data-dir ./tmp_data --download
python trial-and-wearable-engineering/reproduce.py --check all --live-faers
python neuronal-heritability-and-eqtls/reproduce.py --check afg3l2 --live-finngen --data-dir /path/to/public_gwas
python decodeme-partition-and-nulls/reproduce.py --decodeme-dir /path/to/decodeme
python immune-complexes-and-genetics/reproduce.py --check cic --cic-dir /path/to/PXD065439
python pem-bistability-theory/reproduce.py

# Controlled-access modules (point to authorized local mapMECFS / NIH directories):
python dynamic-cpet-and-csf/reproduce.py --check all --mapmecfs-dir /path/to/authorized_dir
python proteomics-iron-lipids-clocks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw \
  --atlas-dir /path/to/gtex_and_hpa --zurich-dir /path/to/zurich_2024 --genetics-dir /path/to/bell_and_decodeme
python microbiome-imp-iml-rgnavus/reproduce.py --data-dir /path/to/mapmecfs --data-dir /path/to/biomapai \
  --microbiome-dir /path/to/zenodo_21302834 --bergen-file /path/to/jciinsight-6-149217-s262.xlsx
python resting-plasma-null-checks/reproduce.py --mapmecfs-dir /path/to/mapmecfs --bergen-dir /path/to/bergen \
  --uk-olink-dir /path/to/zenodo_14772494 --metabolomics-dir /path/to/biomapai_and_mw
```

---

## License

Released under the [MIT License](LICENSE) for scientific research, exploratory replication, and critical review only (not clinical or medical advice).
