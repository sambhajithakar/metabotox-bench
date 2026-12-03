# MetaboTox-Bench

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23402205.svg)](https://doi.org/10.5281/zenodo.23402205)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Data and code for:

> **Machine learning cannot exceed its inputs: rule-based metabolite enumeration bounds
> AI-driven organ toxicity attribution.**
> S. B. Thakar and P. N. Ghorpade, Advanced Bioinformatics, Data Science and Generative AI Unit,
> Aditya BioNova Analytics, Thakar Mala Road, At/Post Haroli, Taluka Shirol,
> District Kolhapur 416102, Maharashtra, India.
> Submitted to Toxicological Sciences, 2026.

Every number in the paper comes from a file in this repository. Nothing is estimated.

## What the paper measures

Pipelines that attribute organ toxicity to a metabolite all begin by *enumerating* candidate
metabolites. A species a generator never proposes cannot be blamed by any model downstream,
so enumeration coverage is a hard ceiling on the whole pipeline — and it is almost never
reported.

On 18 entries whose toxic species is established in the primary literature and whose
structure is publicly retrievable, under one matching routine and one denominator:

| Generator | Rule applications | Coverage | Mean candidate set |
|---|:--:|:--:|--:|
| SyGMa 1.1.0 | 2 | 4/18 = 22.2% | 18 |
| SyGMa 1.1.0 (documented default) | 3 | 7/18 = 38.9% | 82 |
| SyGMa 1.1.0 | 4 | 8/18 = 44.4% | 263 |
| GLORYx rule set, exhaustive | 1 | 7/18 = 38.9% | 14 |
| GLORYx rule set, exhaustive | 2 | **13/18 = 72.2%** | 170 |
| GLORYx rule set, exhaustive | 3 | **15/18 = 83.3%** | 1992 |

Full-InChIKey and skeleton matching agree at every setting, so every miss is a structural
absence rather than a stereochemical near miss. All four parent-driven control entries are
recovered throughout, which places every failure in the generative step rather than in the
matching.

Because both generators run on the same 18 entries, the comparison is paired. For the
GLORYx rule set at two applications against SyGMa at its documented default, 7 entries are
recovered by both, 5 by neither, 6 by the GLORYx rules alone and **none by SyGMa alone**
(exact McNemar on the 6 discordant pairs, p = 0.031). On these entries one rule set's
coverage is a superset of the other's, which is a stronger statement than the difference in
the two percentages.

**Two results.** At matched candidate-set cost, the choice of rule set is worth roughly
thirty points of attainable coverage. And three entries resist both rule sets at every depth
enumerated — methoxyflurane → dichloroacetic acid, leflunomide → teriflunomide, and
benzene → benzene oxide. Benzene is the diagnostic case: phenol, hydroquinone and
1,4-benzoquinone are all covered, but the arene oxide between benzene and phenol is not.
Rule sets encode net transformations and step over transient intermediates, and transient
intermediates are disproportionately the species that do the damage.

## Two limitations that bound every GLORYx number here

1. **GLORYx itself was not run.** GLORYx is FAME 3 site-of-metabolism prediction plus
   reaction rules, and the FAME 3 models are not publicly distributed. What is measured here
   is the **expressive ceiling of the published rule set**: all 260 rules applied
   exhaustively, no site filtering, no scoring. Since FAME 3 can only select among rule
   products, this is a generous **upper bound** on the tool, not a measurement of it.
   **This limitation is lifted in `run4/`**, which measures the complete deployed tool on the
   authors' public server; the rule-set ceiling and the deployed figure are reported separately
   and are never mixed.
2. **The two generators are not independent.** 178 of GLORYx's 260 rules derive from SyGMa,
   so the three shared failures are weaker evidence than agreement between unrelated tools
   would be.

## Runs 3–6: three more generators and one derived analysis

Runs 1 and 2 measured SyGMa (7/18 = 38.9%) and the expressive ceiling of the GLORYx rule set
(13/18 = 72.2%). Runs 3–6 were added between November and December 2026. Each has its own
summary file, which states what it does and does not support; read that before quoting any
number from it.

**`run3/` — BioTransformer 3.0.** The tool itself rather than a rule-set ceiling, and the only
non-rule-based arm. It recovers **benzene oxide**, which neither rule set reaches at any depth.
**Its coverage figure is not usable:** the distributed jar expects a local MySQL database that
is not shipped with it, and without that database some molecules return truncated or empty
output. A hit is therefore sound evidence and a miss is not, so no aggregate recall for
BioTransformer is quoted anywhere. `run3_benzene_oxide_verification.md` records the
verification of the one quotable result.

**`run4/` — GLORYx as deployed.** The complete tool, run on the authors' public NERDD server
(University of Vienna) rather than on its rules. As deployed it reaches **6/17 = 35.3%** of
the toxic species at a mean candidate set of 14.1, against **70.6%** for its own rule set on
the same 17 entries. The six species the rules reach but the tool does not are strictly nested
— none goes the other way — exact p = 0.031. Methanol errored on the service and is excluded,
so n = 17. This separates the *realization* term, the gap between what the rules can express
and what the deployed filter returns; it is not comparable to the tool's published 77% and is
never set beside it.

**`run5/` — MetabolEx.** An independent machine-learning tool from a different group, measured
on its developers' public service. **28.6%** at level 2, where it saturates, against 42.9% for
deployed GLORYx and 71.4% for the rule set on the same 14 evaluable entries; again 6 rules-only
species and 0 tool-only, strictly nested, p = 0.031. So the pattern holds across two unrelated
deployed tools. The two tools are not interchangeable with each other (2 vs 4 discordant,
p = 0.69, non-nested). Methanol and benzene are excluded as zero-node graphs the service never
processed, so n = 14. `mxclient.py` holds the retry cycle that distinguishes a lost result
frame from a genuinely empty answer — without it this run would have reported a false 0%.

**`run6/` — bioactivation classes and route fidelity.** A derived analysis that recomputes no
earlier number. It asks whether the misses are concentrated, and finds that the variable which
concentrates them is not an electrophile class but whether the reaction-rule vocabulary can
write the species at all. Under a six-class taxonomy the 18 species split 13 within the
vocabulary and 5 outside it, with 13/13 reached versus 1/5 (GLORYx rule set 13/13 vs 0/5,
Fisher p = 0.00012; drug level 9/9 vs 0/4, p = 0.0014). **Two caveats belong with that result
and not in a footnote: the taxonomy was written after the hit/miss matrix was seen, so it is
post hoc; and for BioTransformer the association does not hold at all (p = 1.0).** The stronger
part of the run is mechanistic rather than statistical, and uses no hit/miss data: re-running
enumeration from the literature-established proximal metabolite shows that acrolein *is*
reachable at depth 3, but only by routes that are not the documented pathway — aldophosphamide,
cyclophosphamide's textbook proximal metabolite, is absent from the entire exhaustive depth-3
product space of 3,019 products while acrolein is in it. Right product, wrong pathway.
`run6_route_fidelity.md` has that analysis.

## Layout

| Path | What it is |
|---|---|
| `metabotox_bench_gold_set_v0.3.1.csv` | **The current reference set** — 46 entries, 13 columns |
| `metabotox_bench_gold_set_v0.3.csv` | The version archived under version 1 of the Zenodo DOI, kept for provenance |
| `metabotox_bench_gold_set_README.md` | Its documentation and change log |
| `gold_set_references_draft.csv` | One verified primary reference per entry |
| `run1/gold_set_structures_v0.1.csv` | Verified structure table, with provenance per row |
| `run1/build_structures.py` | Builds it, both provenance routes |
| `run1/run1_generator_recall.py` | SyGMa coverage harness |
| `run2/run2_gloryx_rules_recall.py` | GLORYx rule-set coverage harness, with its tripwire |
| `run2/gloryx_reactionrules.csv` | The 260 published GLORYx rules, verbatim — **GPL-3.0, see `run2/GLORYX_NOTICE.md`** |
| `run2/run2_results_d*.csv` | Per-entry results, 1 / 2 / 3 applications |
| `run2/run2_residual_d4.csv`, `_d5.csv` | Depth-4 and depth-5 test on the three residual failures |
| `run2/*.log` | Console logs, including every self-check and cap report |
| `run2/run2_summary.md` | Full run record: what was and was not run, both harness traps |
| `run3/run3_summary.md` | BioTransformer 3.0 run record, with the MySQL caveat that makes its coverage figure unusable |
| `run3/run3_biotransformer_recall.py`, `run3_verify_benzene_oxide.py` | Its harness and the benzene oxide verification |
| `run4/run4_summary.md` | GLORYx as deployed on the NERDD server: what was run, the reproduction check, every exclusion |
| `run4/submit.py`, `poll.py`, `run4_full.py`, `repro.py` | The service harness and the reproduction run |
| `run4/run4_raw_results.json`, `run4_repro_results.json` | The server's raw returns, kept so the measurement survives the service |
| `run5/run5_summary.md` | MetabolEx run record |
| `run5/mxclient.py` | Its client, including the retry cycle that separates a lost frame from an empty answer |
| `run5/run5_raw_a.json`, `run5_raw_b.json`, `run5_empty_a.json` | Raw returns, including the rows excluded from n = 14 |
| `run6/run6_summary.md` | Bioactivation-class analysis, with the post-hoc and BioTransformer caveats stated in it |
| `run6/run6_route_fidelity.md` | The route-fidelity result: right product, wrong pathway |
| `run6/run6_bioactivation_classes.py`, `run6_route_trace_*.py` | Its scripts; they recompute no Run 1–5 number |
| `figures/make_figures.py` | Regenerates all three figures from the result files |

## Reproducing

```
python -m venv venv && . venv/bin/activate
pip install "setuptools<81"
pip install --no-build-isolation sygma       # see run1/run1_README.md for why
pip install rdkit py2opsin matplotlib
python run2/run2_gloryx_rules_recall.py      # see the script for depth arguments
python figures/make_figures.py
```

`figures/make_figures.py` reads every number from the result files rather than having them
typed in, and asserts that all four parent-driven control rows are recovered in every file it
reads, so a harness regression cannot be plotted silently.

The Run 3–6 scripts are deposited **as they were run**, which means several of them carry
absolute paths into the authors' working directory (`/mnt/project-files/adme/...`) for the gold
set and the Run 2 result files. Those paths are left alone deliberately: the scripts are the
record of what produced the numbers, and silently rewriting them would break that. To re-run
one, point the `GOLD`, `RUN2`, `RUN4` and `ADME` constants at the equivalent files in this
repository. Runs 4 and 5 additionally need network access to their respective public services,
which the authors host and this repository does not control.

## Two traps worth knowing about if you build on this

1. **GLORYx's SMIRKS need explicit hydrogens.** They are written for CDK and name hydrogen as
   a real atom, so on an implicit-hydrogen RDKit molecule almost every rule fails to match
   *without raising anything*. Our first run reported 38.9% at two applications instead of
   72.2%, with a mean candidate set of 4 instead of 170 — and the wrong number was plausible
   because it happened to equal SyGMa's default. `run2_gloryx_rules_recall.py` now refuses to
   print any coverage figure unless paracetamol yields at least ten products in one step with
   NAPQI among them.
2. **Keep the parent in the candidate bag.** SyGMa's `to_list()` includes the root. Removing
   the parent silently destroys the four parent-driven control rows while leaving the eighteen
   real rows untouched, so the control stops controlling and nothing looks wrong.

## Which version of the reference set to use

Use **`metabotox_bench_gold_set_v0.3.1.csv`**. It differs from the archived `v0.3` in two
ways and in no others — every mechanism, structure, organ and endpoint field is byte-identical
across all 46 rows:

- a new `primary_reference` column carrying the citation key of the primary reference for each
  entry, matching Table 5 of the paper;
- `citation_status` now reads `verified_primary` for all 46 rows, where `v0.3` still read
  `needs_primary_ref` for 45 of them.

`v0.3` was written before the reference curation was finished, so its `citation_status`
column contradicted the paper's Table 5. The paper states this discrepancy rather than
quietly correcting it, and `v0.3` is kept here unchanged so the archived record and this
repository can be compared.

## Relation to the Zenodo deposit

Three DOIs, each with a different job.

**https://doi.org/10.5281/zenodo.23402204** is the concept DOI. It always resolves to the
newest version and is the right link for general reuse.

**https://doi.org/10.5281/zenodo.23402205** is version 1 (17 October 2026, 37 files). This is
the DOI the paper cites. It is immutable and is the record of what was submitted.

**https://doi.org/10.5281/zenodo.23700417** is version 3 (27 October 2026, 42 files): everything
in version 1 together with `v0.3.1` of the reference set and the 400 dpi TIFF figures.

**https://doi.org/10.5281/zenodo.24741121** is version 4 (2 December 2026, 49 files), which adds
the Run 3 files. **Runs 4, 5 and 6 are in this repository but are not yet in any deposit**; they
are intended for the next version.

One note on reproducibility that applies only to Runs 4 and 5: both numbers depend on services
their authors host, and may not be reproducible if those services change or are withdrawn. The
raw returns are kept here for exactly that reason. Run 6 depends on nothing but the deposited
rule file and RDKit.

This repository is where corrections land first. Where it and a published version disagree,
the version DOI is the record of that point in time and this repository is the current state.


## Licence

Our code and data: MIT (see `LICENSE`).
`run2/gloryx_reactionrules.csv` is third-party content under **GPL-3.0** — see
`run2/GLORYX_NOTICE.md` and `run2/GLORYX_LICENSE_GPL-3.0.txt`.
