# Exploratory Cross-Cohort ME/CFS Analyses and Negative Controls

> **Research use only — not clinical advice.** Everything here is exploratory research for hypothesis testing and future study design, not medical or diagnostic guidance.

This repository holds 13 standalone Python modules testing which biological ideas in ME/CFS repeat across cohorts and which weaken or disappear under basic controls. Audits of specific published papers live separately in [`mecfs-cross-cohort-audit-2026`](https://github.com/mecfs-open-audit-2026/mecfs-cross-cohort-audit-2026).

*About this repository (updated 2026-12-23):* Analyses and text were drafted with AI-assisted workflows and checked with runnable scripts; AI-assisted reviews can make mistakes or overreach. Earlier sections underwent a second internal statistical check (independent code and text re-checks on the same public summaries; full records of those checks are not documented in this repository), while newer follow-up notes (labeled on each page, some without tables or scripts in this repository yet) have not been re-checked internally. **No external human domain expert has formally reviewed or signed off on this repository.** Nine modules run on public data; four marked *(mapMECFS)* require your own authorized copy of controlled-access cohorts (zero private files, per-participant rows, or participant IDs are shared here). To report an error, request a correction, or share data or code, open a GitHub Issue on this repository.

*Status labels (matched at the top of every module):* **Exploratory** means a candidate hypothesis without settled external replication; **Mixed** means some shifts repeat while controls or confounds leave the mechanism open or negative; **Consistent pattern** means an observational shift seen across more than one cohort without establishing causation; **Null check** means tested candidates show no clear signal within available statistical power; **Benchmark** and **Methods tool** cover trial-design and measurement checks only (not medical guidance).

## Bottom line

- **Inherited risk points weakly toward brain neurons, with no clear drug target yet.** Across five biobanks, common ME/CFS genetic risk looks similar in women and men and leans toward brain and striatal neuron genes — a broad pattern also seen in depression, schizophrenia, body weight, and study participation. Only one region (`20q13.13`) reaches standard significance in DecodeME alone (smaller elsewhere, shared with fibromyalgia and depression), and candidate leads (`UGP2`, `ANKS1B`, `ORC4`, rare `FKTN`) remain unestablished.
- **Resting blood proteins and metabolites overlap heavily with low activity and general chronic illness.** Proteins that appear lower in ME/CFS (such as `NOTCH3`, `COMP`, `ANTXR2`, and `MYL3`) also drop in many other chronic illnesses or track lower physical activity, with no genetic evidence that they cause ME/CFS. Plasma free glucuronate is modestly higher on average across six cohorts (+0.35 SD), but it is not unusual among 524 tested metabolites, flat in one cohort, and unsettled for medication effects.
- **Gut shifts repeat, while muscle capillary differences remain unresolved.** Lower gut bacterial diversity, higher *R. gnavus*, and a handful of microbial metabolites repeat across cohorts, though genetics show no gut cause. One biopsy study reports 31% fewer capillaries per muscle fiber, but conflicting bed-rest studies leave the role of long-term inactivity open.
- **Several widely discussed causes test negative within the power of available data.** Across 111 paired exercise blood-RNA runs, no viral, retroviral, or splicing reactivation appears during post-exertional crashes. Cell-nucleus mitochondrial genetics, blood-brain-barrier genetics, autoimmune-scale immune enrichment, thyroid/cortisol genetics, and resting serotonin, clotting, and mold panels also show no clear signal.

## Biological leads and cross-cohort checks (6 modules)

Ordered by scientific importance. Click any topic for its plain-English summary, exact caveats, `DETAILS.md` tables, and `reproduce.py` script.

| Topic | Status | What the data show |
|---|---|---|
| [Brain & striatal neuron genetics](striatal-eccentric-msn-genetics/) | Exploratory | Common risk leans toward brain and striatal neuron genes similarly in women and men, matching a broad neuro-behavioral pattern. Only `20q13.13` passes genome-wide significance in DecodeME alone, and none of 53 candidate drug or physiological traits shows a causal genetic signal. |
| [Blood proteomics, iron & aging clocks](proteomics-iron-lipids-clocks/) *(mapMECFS)* | Mixed | Top depleted blood proteins track reduced physical activity or drop across many common diseases, with no genetic evidence of causation and normal aging clocks. Free glucuronate averages +0.35 SD higher across six cohorts but is not exceptional across 524 metabolites and remains unsettled for medications. |
| [Gut microbiome & microbial metabolites](microbiome-imp-iml-rgnavus/) *(mapMECFS)* | Consistent pattern | Lower gut diversity, higher *R. gnavus*, lower plasma imidazole lactate and indolelactate, and higher methionine sulfoxide repeat across cohorts. Genetics show no gut cause, and clinic overlap inflates classifier transfer. |
| [`UGP2` & `CSE1L` brain/muscle regulation](ugp2-nt5c2-muscle-splicing/) | Exploratory | `2p15` (`UGP2`) remains sub-threshold without outside replication, and `20q13.13` leaves `CSE1L` versus `STAU1` open. Splicing and pre-specified antioxidant sets are unshifted, and none of 31 muscle perturbation arms cleanly raises `UGP2` and glycogen together. |
| [Muscle capillaries vs bed rest](muscle-biopsy-vs-bedrest/) | Mixed | One study reports 31% fewer capillaries per muscle fiber in ME/CFS (-21% at matching daily step counts). Conflicting 60-day bed-rest benchmarks (-3.6% vs ~-19%) leave long-term inactivity unresolved. |
| [Post-exertion crashes & spinal fluid](dynamic-cpet-and-csf/) *(mapMECFS)* | Mixed | Across 111 paired exercise blood-RNA runs, zero viral, retroviral, or splicing reactivation appears during crashes, and a platelet-adjusted 2-day exercise proteomics re-run finds 0 of 1,359 hits (powered only for larger shifts). One Long COVID biopsy study shows nominal post-exertion stain and metabolite shifts. |

## Negative checks and trial tools (7 modules)

| Topic | Status | What the data show |
|---|---|---|
| [Shared vs distinct ME/CFS heritability](decodeme-partition-and-nulls/) | Null check | About a third of ME/CFS heritability is not predicted by fibromyalgia, depression, or education, but subtracting those traits leaves zero genome-wide significant loci. Cited `IDO2`, `MTHFR`, and `TRPM3` candidate variants show no ME/CFS link. |
| [Immune, vascular & mitochondrial genetics](neuronal-heritability-and-eqtls/) | Null check | Rules out autoimmune-scale immune-cell genetic enrichment (modest 2–3× enrichment stays open) and places ~0.6% of heritability in the major histocompatibility complex (MHC). No blood-brain-barrier or nuclear mitochondrial genetic signal appears. |
| [Resting blood panels (serotonin, clotting, mold)](resting-plasma-null-checks/) *(mapMECFS)* | Null check | Serotonin, thyroid, cortisol, mold, and chronic post-COVID lipids show no average shift from controls. Nearly half of tested clotting proteins pass equivalence checks, while `PRCP` and `IL13` are only nominally higher. |
| [Antibody-bound complement (`C4d/gamma`)](complement-c4d-cleavage-cic/) | Null check | A reported `C4d/gamma` shift reflects higher `C4` chains rather than lower `C4d` and cannot be separated from lab run order. It does not replicate in neat post-COVID plasma. |
| [Immune complexes, `HLA`, `KMO` & sleep genetics](immune-complexes-and-genetics/) | Null check | `FCN3` is only nominal and `IGLV2-11` is null in ME/CFS. Multiple-sclerosis allele `HLA-DRB1*15:01` and two `KMO` variants show no association with ME/CFS. |
| [Published human drug & sleep perturbations](randomized-human-perturbations/) | Benchmark | Re-checks `RituxME` variance bounds, siltuximab, sleep-loss MRI, IV iron (null for fatigue in kidney-transplant patients), rovunaptabin, and kidney-anemia trials. |
| [Wearables, pacing & trial engineering](trial-and-wearable-engineering/) | Methods tool | 28-day log step counts cut measurement noise versus 7-day averages, and `ANTXR2` tracks objective activity and endurance training. Includes pacing-threshold simulations and OpenFDA co-reporting checks. |

## How to run

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <folder-name>/reproduce.py
```

Each folder's `README.md` lists exact flags (`--download`, `--public-only`, `--mapmecfs-dir`) and links to `DETAILS.md` for full cohort tables, statistical power, and DOIs. Independent labs, countries, and sample types (serum vs plasma) are kept separate, and duplicate deposits (`PAD000026` and Bergen `hoel_mmc2.xlsx`) are counted once. Released under the [MIT License](LICENSE) for research and critical review only.
