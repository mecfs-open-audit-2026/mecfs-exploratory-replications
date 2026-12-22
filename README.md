# Exploratory Cross-Cohort ME/CFS Analyses, Perturbation Checks, and Negative Controls

> **Research use only — not clinical advice:** All analyses, biological hypotheses, and drug-target screens here are exploratory and intended for scientific research and future trial design. No clinical treatment, screening protocol, or diagnostic test is established here.

This repository collects standalone Python scripts and cross-cohort summaries testing which biological ideas in myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) hold up across independent studies and which weaken or fail under basic controls. Every module has been cross-checked against independent re-derivations from the underlying datasets and is ranked strictly by scientific importance below, regardless of public or controlled-access data source. Pure forensic audits of published papers live separately in [`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026).

*Scope and transparency:* These analyses began as an AI-assisted review across public and authorized datasets. **Public** modules run directly from open repositories without credentials, while **Controlled + Public** modules require your own authorized copy of mapMECFS or NIH cohorts; no controlled-access files or participant identifiers are redistributed here, and all computational structure, splicing, or drug-screen predictions require laboratory testing.

---

## At a Glance

- **Inherited risk points mainly to brain neurons, similarly in women and men.** Across five biobanks (26,871 health-record and 32,666 survey cases), common risk variants sit outside coding exons and enrich in brain tissue and striatal medium spiny neurons (first reported alongside `TSHZ3` by Maccallini, May 2026), with a female–male autosomal genetic correlation of 1.01. External health-record replication holds for 21 of 29 loci shared with fibromyalgia versus 43 of 87 (chance) without it, so individual regulatory leads (`TSHZ3`, `ANKS1B`, `UGP2`, `CSE1L`) and rare `FKTN` variants still need external validation.
- **One vascular blood protein (`NOTCH3`) repeats in UK Biobank while `MMP9` does not — but `NOTCH3` is not disease-specific.** Using corrected platelet controls (`PF4`, `PPBP`) across four ME/CFS aptamer cohorts (two serum, two plasma), `NOTCH3` averages lower (strongest in men across 5 of 5 cohorts, -0.54 SD) and repeats lower in UK Biobank plasma (-0.27 SD, Beentjes 2025). However, it also falls across 18 of 20 prevalent chronic diseases in UK Biobank (GERD, dyslipidemia, smoking, BMI, medication count), is flat or higher in chronic Long COVID, and is genetically non-causal. Meanwhile `MMP9` fails UK Biobank replication (+0.09), lower female hepcidin (-0.52) remains unreplicated externally, and `ANTXR2` tracks measured daily steps more closely than self-reported disability.
- **Gut and muscle differences repeat, but their causes remain open.** Lower imidazole lactate and indolelactate, higher methionine sulfoxide, lower gut species richness, and higher *Ruminococcus gnavus* repeat across cohorts without genetic evidence of a gut cause. In skeletal muscle, one cohort (Charlton & Wüst 2026) reports 31% fewer capillaries per fiber (-21% sex-adjusted at matched steps), but conflicting 60-day bed-rest benchmarks (-3.6% vs ~-19%) and a 22% baseline control gap leave long-term inactivity unresolved.
- **Several widely cited causes fail genetic or raw-data checks.** Cell-nucleus mitochondrial genes (`MitoCarta 3.0`), blood mitochondrial DNA copy number, a unified `UGP2`–`FKTN` matriglycan pathway (0 of 5 layers), autoimmune-scale chromosome 6 enrichment (modest ~2–3× enrichment stays open), exercise-triggered viral, retrovirus, or whole-blood splicing shifts across 111 RNA-seq runs, biological aging clocks (9 organ and 5 methylation clocks), and routine resting blood panels (serotonin, thyroid, cortisol, mold, chronic post-COVID lipids) show no clear support.

---

## Module Index (Ordered Strictly by Scientific Importance)

Status labels used uniformly across both tables:
- **Consistent pattern** — repeats across multiple analyzed cohorts here, while cause, specificity, or independent external replication remains open.
- **Mixed** — some signals hold across cohorts while others fail replication or stay confounded.
- **Exploratory** — early mechanistic or genetic lead needing fresh cohort or wet-lab confirmation.
- **Null check** — negative control, boundary test, or non-replicated single-study claim.
- **Benchmark / tool** — published-trial check, wearable metric, or trial-design reference.

Each folder holds a short plain-English `README.md`, a companion `DETAILS.md` with full tables and sensitivity checks, and `reproduce.py`.

### Cross-Cohort Leads and Active Hypotheses (6 modules)

| Module | Status | Data | What We Tested and What Held Up |
|---|---|---|---|
| [`striatal-eccentric-msn-genetics/`](striatal-eccentric-msn-genetics/) | Consistent pattern | Public | **Which organs and genes carry inherited risk?** Common risk enriches in brain neurons (especially striatal medium spiny neurons) similarly in women and men; splicing leads and rare `FKTN` variants (plus 3D `Boltz-2` screens) still need outside replication. |
| [`proteomics-iron-lipids-clocks/`](proteomics-iron-lipids-clocks/) | Mixed | Controlled + Public | **Do resting blood proteins, iron stores, or aging clocks separate ME/CFS?** Lower `NOTCH3` repeats in UK Biobank plasma (strongest in men) but drops across 18 of 20 prevalent chronic diseases and not in chronic Long COVID; `MMP9` fails UKB, female hepcidin is unreplicated externally, `ANTXR2` tracks steps, and aging clocks are normal. |
| [`microbiome-imp-iml-rgnavus/`](microbiome-imp-iml-rgnavus/) | Consistent pattern | Controlled + Public | **Do gut bacteria and microbial blood metabolites differ or cause ME/CFS?** Lower imidazole lactate and indolelactate, higher methionine sulfoxide, lower richness, and higher *R. gnavus* repeat across cohorts, but clinic overlap limits classifier transfer and genetics show no gut cause. |
| [`ugp2-nt5c2-muscle-splicing/`](ugp2-nt5c2-muscle-splicing/) | Exploratory | Public | **Do risk variants disrupt `UGP2` glycogen or `CSE1L` pathways in brain and muscle?** Variants align with `UGP2` RNA in astrocytes and muscle (retinoic acid activates `UGP2` and glycogen genes in human astrocytes) and `CSE1L` in muscle fibers; NIH muscle splicing remains unconfirmed. |
| [`muscle-biopsy-vs-bedrest/`](muscle-biopsy-vs-bedrest/) | Mixed | Public | **Does muscle capillary loss in ME/CFS exceed physical inactivity?** One cohort finds 31% fewer capillaries per fiber (-21% sex-adjusted at matched steps), but conflicting 60-day bed-rest benchmarks and a 22% control baseline gap leave long-term inactivity open. |
| [`dynamic-cpet-and-csf/`](dynamic-cpet-and-csf/) | Mixed | Public + Controlled | **Does exercise trigger viral reactivation or blood splicing, and what changes in muscle or spinal fluid?** Exercise yields zero viral, retrovirus, or whole-blood splicing hits across 111 runs; in one Long-COVID study, muscle `SDH` staining drops nominally and plasma `FAICAR` shifts a week later. |

### Negative Checks, Non-Replicated Claims, and Trial Tools (7 modules)

| Module | Status | Data | What We Tested and What Held Up |
|---|---|---|---|
| [`decodeme-partition-and-nulls/`](decodeme-partition-and-nulls/) | Null check | Public | **How much ME/CFS heritability is distinct from fibromyalgia, depression, and education?** About one third (32%–37%) is not linearly predicted by those traits, and claimed `IDO2`, `MTHFR`, and five `TRPM3` candidate variants show no ME/CFS association. |
| [`neuronal-heritability-and-eqtls/`](neuronal-heritability-and-eqtls/) | Null check | Public | **Does inherited risk enrich in immune or blood-vessel cells as in autoimmunity?** Immune open chromatin and single-cell data rule out autoimmune-scale enrichment (modest enrichment stays open), and blood-vessel barrier cells show no genetic enrichment. |
| [`resting-plasma-null-checks/`](resting-plasma-null-checks/) | Null check | Controlled + Public | **Do popular resting blood panels differ on average?** Serotonin, thyroid, cortisol, mold, and chronic post-COVID lipids show no average shift from controls, 29 of 69 clotting proteins pass uncorrected equivalence, and a Japanese serum deposit has a three-year storage gap. |
| [`complement-c4d-cleavage-cic/`](complement-c4d-cleavage-cic/) | Null check | Public | **Does a single-study `C4d/gamma` ratio in captured antibodies generalize?** The lower ratio in `PXD065439` reflects higher `C4` gamma and beta (not lower `C4d`) and does not repeat in four post-COVID plasma cohorts or Oslo extracellular vesicles (`PXD072203`). |
| [`immune-complexes-and-genetics/`](immune-complexes-and-genetics/) | Null check | Public | **Do antibody-complex hits, `HLA-DRB1*15:01`, or `KMO` variants hold up?** `FCN3` is only nominal and `IGLV2-11` is null in ME/CFS; multiple-sclerosis allele `HLA-DRB1*15:01` shows no ME/CFS link; and two `KMO` variants are unrelated to ME/CFS. |
| [`randomized-human-perturbations/`](randomized-human-perturbations/) | Benchmark / tool | Public | **Do randomized human interventions back observational ME/CFS hypotheses?** Healthy sleep loss, rituximab, siltuximab, rovunaptabin, anemia drugs, IV iron, and transient Day-28 prednisolone (`PreVitaCOV`) show why observational shifts rarely yield durable clinical gains. |
| [`trial-and-wearable-engineering/`](trial-and-wearable-engineering/) | Benchmark / tool | Public | **How do wearables, heart-rate pacing, and trial designs affect ME/CFS studies?** Averaging 28 days of log-steps cuts variance versus 7-day raw steps (wide uncertainty in 27 people), heart-rate pacing depends on assumed thresholds, and `ANTXR2` highlights tracking daily steps. |

---

## Quick Start

Install dependencies once, then run any public module directly (see each folder's `README.md` for optional flags and controlled-access directory paths):

```bash
pip install -r requirements.txt
python striatal-eccentric-msn-genetics/reproduce.py
python dynamic-cpet-and-csf/reproduce.py --public-only --cache-dir ./cache
python muscle-biopsy-vs-bedrest/reproduce.py --download
```

Summaries separate independent laboratories, countries, and sample types (serum vs plasma) and deduplicate identical deposits (`PAD000026` and Bergen `hoel_mmc2.xlsx` are counted once). Released under the [MIT License](LICENSE) for research and critical review only (not clinical advice).
