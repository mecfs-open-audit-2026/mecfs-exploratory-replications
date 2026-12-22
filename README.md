# Exploratory Cross-Cohort ME/CFS Analyses and Negative Controls

> **Research use only — not clinical advice.** Everything here is exploratory research for hypothesis testing and future study design, not medical or diagnostic guidance.

This repository contains 13 standalone Python modules testing which biological ideas in ME/CFS hold up across multiple cohorts and which weaken or fail under basic controls. Parts of these modules have been independently reviewed; results from our own later re-runs (marked below) have not. Audits of specific published papers live separately in [`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026).

*Transparency and data access:* These checks began as an AI-assisted review. Nine modules run directly on public data; four marked *(mapMECFS)* require your own authorized copy of controlled-access cohorts (no private files or participant IDs are shared here). All computational structure, splicing, and drug predictions require lab validation.

## Bottom line

- **Inherited risk leans toward brain neurons, similarly in women and men — with no proven drug target yet.** Across five biobanks, common ME/CFS risk sits mainly outside coding exons and leans toward brain genes and striatal medium spiny neurons as a class with no detectable sex difference. In our own re-run (not yet externally checked), neural knockouts show no single shared global profile, converging instead at the pathway level on striatal dopamine/cAMP signaling, while individual leads (`TSHZ3`, `ANKS1B`, `UGP2`, `CSE1L`, rare `FKTN`) need external replication (direction agrees at 21 of 29 loci that are also associated with fibromyalgia, and at 43 of 87 that are not — the latter no better than chance).
- **Resting blood proteins mostly fail out-of-sample or specificity checks.** Lower `NOTCH3` passed one pre-set UK Biobank test (with poor health built into the comparison; larger male drop was post hoc and not confirmed in UK Biobank), yet it is also lower in 18 of 20 common diagnoses (as are 91 of 2,940 proteins) and mixed in Long COVID, leaving specificity unestablished. `MMP9` fails UK Biobank, lower female hepcidin is unreplicated externally, and aging clocks are normal.
- **Gut differences repeat; a muscle difference is reported in one cohort, and cause versus consequence stays open.** Lower gut species richness, higher *R. gnavus*, lower plasma imidazole lactate and indolelactate, and higher methionine sulfoxide repeat across studies, and one biopsy study reports 31% fewer capillaries per muscle fiber (-21%, -38% to -0.5% at overlapping daily steps) — yet conflicting bed-rest benchmarks, long illness duration, and clinic overlap leave their origin unresolved.
- **Several major proposed causes find no support in raw data.** Across 111 paired exercise RNA-seq runs, zero viral, retrovirus (`HERV`), or blood-splicing reactivation appears during crashes; cell-nucleus mitochondrial genetics, blood-brain-barrier genetics, autoimmune-scale immune-chromatin enrichment (modest ~2–3× enrichment stays open), thyroid/cortisol genetics, and resting clotting/serotonin/mold panels all test negative within their statistical power bounds.

## Biological leads and cross-cohort checks (6 modules)

Ordered by importance. Click any topic for its short summary, full tables (`DETAILS.md`), and reproduction script.

| Topic | Status | What the data show |
|---|---|---|
| [Brain & striatal neuron genetics](striatal-eccentric-msn-genetics/) | Exploratory | Common risk leans toward brain genes and striatal medium spiny neurons as a class similarly in women and men; in our own re-run (not yet externally checked), neural knockouts show modular routes (null globally, converging on striatal dopamine/cAMP), while individual leads need external validation. |
| [Blood proteomics, iron & aging clocks](proteomics-iron-lipids-clocks/) *(mapMECFS)* | Mixed | Lower `NOTCH3` passed one pre-set UK Biobank test (poor-health filter built in), drops in some common conditions and is higher in others, and is mixed in Long COVID; in our own true-platelet re-run (not yet externally checked), `ANTXR2` remains the top objective-activity protein (two cohorts; not tested outside the scan), pooled female hepcidin stays lower, `ALDOA` falls only in Cornell plasma while the two serum cohorts are unchanged, and within-patient `LEP` is null; `MMP9` fails UKB, and clocks are normal. |
| [Gut microbiome & microbial metabolites](microbiome-imp-iml-rgnavus/) *(mapMECFS)* | Consistent pattern | Lower gut richness, higher *R. gnavus*, lower plasma imidazole lactate and indolelactate, and higher methionine sulfoxide repeat across cohorts, but genetics show no gut cause and clinic overlap inflates classifier transfer. |
| [`UGP2` & `CSE1L` brain/muscle regulation](ugp2-nt5c2-muscle-splicing/) | Exploratory | Risk variants align with `UGP2` and `CSE1L` (at `1q25.1`, `PRDX6` is downgraded in our own Stage 24 check by neighbor `SLC9C2`, an opposing `cis`-pQTL, non-UKB null, and null blood proteomics — not yet externally checked); NIH splicing is unconfirmed, pre-specified `NRF2` target sets are unchanged in NIH muscle, retinoic acid does not consistently raise `UGP2`, and in our own re-runs (not yet externally checked), `NQO1` coding variants show no ME/CFS association, `NQO1` changes little after composition adjustment, and 0/31 muscle perturbation arms raise `UGP2` + glycogen without trade-offs. |
| [Muscle capillaries vs bed rest](muscle-biopsy-vs-bedrest/) | Mixed | One published study reports 31% fewer capillaries per fiber in ME/CFS, but conflicting 60-day bed-rest benchmarks (-3.6% vs ~-19%) and a 22% baseline control gap leave long-term inactivity unresolved. |
| [Post-exertion crashes & spinal fluid](dynamic-cpet-and-csf/) *(mapMECFS)* | Mixed | 111 paired exercise RNA-seq runs show zero viral, `HERV`, or blood-splicing reactivation during crashes, and our own true-platelet 2-day CPET proteomics re-run (one cohort, 108–124 people, powered only for ~0.6–0.7 SD group-by-time gaps) yields 0 of 1,359 hits (not yet externally checked); one Long COVID study shows nominal post-exertion muscle stain shifts and 1-week plasma `FAICAR` changes. |

## Negative checks and trial tools (7 modules)

| Topic | Status | What the data show |
|---|---|---|
| [Shared vs distinct ME/CFS heritability](decodeme-partition-and-nulls/) | Null check | Roughly a third (32%–37%) of ME/CFS heritability is not linearly predicted by fibromyalgia, depression, and education; cited `IDO2`, `MTHFR`, and five `TRPM3` candidate variants show no ME/CFS link. |
| [Immune, vascular & mitochondrial genetics](neuronal-heritability-and-eqtls/) | Null check | Rules out autoimmune-scale immune-chromatin enrichment (modest ~2–3× enrichment stays open), places ~0.6% of heritability in the MHC, and finds no blood-brain-barrier or cell-nucleus mitochondrial genetic signal. |
| [Resting blood panels (serotonin, clotting, mold)](resting-plasma-null-checks/) *(mapMECFS)* | Null check | Serotonin, thyroid, cortisol, mold, and chronic post-COVID lipids show no average shift from controls; 29 of 69 clotting proteins pass uncorrected equivalence, while `PRCP` and `IL13` are nominally higher. |
| [Antibody-bound complement (`C4d/gamma`)](complement-c4d-cleavage-cic/) | Null check | A single-study `C4d/gamma` ratio in captured antibodies (`PXD065439`) reflects higher `C4` gamma/beta rather than lower `C4d`, cannot be separated from run order in post-COVID ME/CFS, does not replicate in post-COVID neat plasma, and is neither confirmed nor excluded by Oslo blood vesicles. |
| [Immune complexes, `HLA`, `KMO` & sleep genetics](immune-complexes-and-genetics/) | Null check | `FCN3` is only nominal and `IGLV2-11` is null in ME/CFS; multiple-sclerosis allele `HLA-DRB1*15:01` and two `KMO` variants show no ME/CFS association. |
| [Published human drug & sleep perturbations](randomized-human-perturbations/) | Benchmark | Re-checks `RituxME` variance bounds, siltuximab, healthy sleep-loss MRI, IV iron (null fatigue in kidney-transplant recipients), rovunaptabin (favored drug on three unadjusted fatigue scales despite saline autoantibody loss), and active-comparator kidney-anemia trials (testing drug class, not anemia correction). |
| [Wearables, pacing & trial engineering](trial-and-wearable-engineering/) | Methods tool | 28-day log step counts cut noise versus 7-day raw steps (wide uncertainty in 27 people), in our own true-platelet proteomics re-run (not yet externally checked), `ANTXR2` remains the top objective-activity protein (step count in Bergen, active minutes in Cornell; 104 patients, two cohorts; not tested outside the scan), pacing simulations depend on assumed thresholds, and OpenFDA checks highlight co-reporting caveats. |

## How to run

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <folder-name>/reproduce.py
```

Each folder's `README.md` gives exact flags (`--download`, `--public-only`, `--mapmecfs-dir`) and links to `DETAILS.md` for full cohort tables and DOIs. Independent labs, countries, and sample types (serum vs plasma) are kept separate, and duplicate deposits (`PAD000026` and Bergen `hoel_mmc2.xlsx`) are counted once. Released under the [MIT License](LICENSE) for research and critical review only.
