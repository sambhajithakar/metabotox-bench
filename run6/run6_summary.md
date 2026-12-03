# Run 6 — is the coverage failure concentrated in particular bioactivation chemistry?

2 December 2026. Derived analysis only: **no number from Runs 1–5 is recomputed or
changed.** The per-species hit/miss columns are read from
`run3/run3_three_generator_comparison.csv`, `run4/run4_results.csv` and
`run5/run5_results_a.csv` as they stand, and the rule harness is Run 2's,
loaded unchanged.

Files: `run6_bioactivation_classes.py` (the analysis), `run6_classification.csv`
(the per-species table), `run6_analysis.txt` (printed output),
`run6_rule_vocabulary_test.csv`, `run6_route_fidelity.md` (the route traces),
`run6_route_trace_*.py`, `run6_depth_series.py`.

---

## The answer in one paragraph

**The misses are concentrated, and not in a bioactivation class — in whether the
toxic species is a stable metabolite the rule vocabulary can write.** Classifying
all 18 metabolite-driven transformations by the kind of step that generates the
toxic species splits them 13 / 5. All 13 whose generating step is an ordinary
enzymatic transformation on a retained or cleanly cleaved skeleton are reached by
at least one generator, and all 13 are reached by the GLORYx rule set within the
matched two-application budget. Of the 5 whose generating step is either
non-enzymatic or produces a transient intermediate, **0 are reached by any of the
four rule-based arms** (SyGMa, the GLORYx rule set, deployed GLORYx, MetabolEx) and
1 is reached by BioTransformer 3.0 — benzene oxide, the transient-intermediate case.
For the GLORYx rule set the association is 13/13 against 0/5, Fisher exact
two-sided **p = 0.00012**; the union across tools is 13/13 against 1/5,
**p = 0.0016**; at drug level, excluding benzene as the one compound spanning both
groups, 9/9 against 0/4, **p = 0.0014**. The structure is ordinal and without
exception: every within-vocabulary species is reachable at depth ≤ 2, the two
species needing a spontaneous elimination first appear at depth 3, and the three
remaining are absent at every depth tested (exhaustively to depth 5, 30k / 60k / 7k
distinct products). And the two depth-3 "hits" are reached **by routes that are not
the documented bioactivation mechanism** — for cyclophosphamide, aldophosphamide
itself is absent from the entire exhaustive depth-3 product space. So the failure is
not that the enumerators run out of budget; it is that they are enumerating
structures rather than bioactivation pathways, and the two coincide exactly where
the chemistry is simple.

## The table

Full version with per-species mechanism citations in `run6_classification.csv`.

| Class | n | Reached by ≥1 tool | GLORYx rule set, depth ≤ 2 | First reachable depth |
|---|---|---|---|---|
| **T1** functional-group modification, skeleton retained | 8 | 8/8 | 8/8 | 1–2 |
| **T2** enzymatic scission releasing a toxic fragment | 4 | 4/4 | 4/4 | 1–2 |
| **T3** conjugation-dependent activation | 1 | 1/1 | 1/1 | 2 |
| *subtotal, within vocabulary* | **13** | **13/13** | **13/13** | **≤ 2** |
| **T4** obligatory non-enzymatic step | 3 | 0/3 | 0/3 | 3 (×2), never (×1) |
| **T5** transient intermediate stepped over | 1 | 1/1 (BioTransformer only) | 0/1 | never |
| **T6** enzymatic reaction type absent from the vocabulary | 1 | 0/1 | 0/1 | never |
| *subtotal, outside vocabulary* | **5** | **1/5** | **0/5** | **3 or never** |

Per generator (rows that tool could evaluate):

| Generator | Within | Outside | Fisher p |
|---|---|---|---|
| GLORYx rule set, 2 applications | 13/13 | 0/5 | **0.00012** |
| SyGMa default | 7/13 | 0/5 | 0.101 |
| GLORYx as deployed | 6/12 | 0/5 | 0.102 |
| MetabolEx level 2 | 4/10 | 0/4 | 0.251 |
| BioTransformer 3.0 | 4/12 | 1/5 | 1.000 |
| union of all five | 13/13 | 1/5 | **0.0016** |

Only the GLORYx rule set reaches significance on its own, because it is the only
arm with high enough within-vocabulary coverage for the contrast to have power.
The three deployed/filtered arms all show 0 outside and roughly half within, in the
same direction, at n too small to be significant individually. **For BioTransformer
the association is absent** — it is the one tool that is not rules-plus-filter, and
it is the one that recovers the transient intermediate while covering the easy
classes worse. That is the honest reading and it should be reported, not buried: the
finding is a property of rule-plus-filter enumerators, which is three of the four
tools and all of the deployed ones.

## What is ours and what is sourced

**Ours, and stated as ours:** the six-class taxonomy. It is not adapted from any
published scheme and none is claimed. The axis is deliberately not the usual
electrophile taxonomy (quinone / epoxide / nitrenium / acyl halide); it is *what
kind of step generates the species, seen from a reaction-rule vocabulary*. The
gold set's existing `mechanism_class` column does not encode this — it mixes
electrophile labels with toxicodynamic mechanism (GSH depletion, BSEP inhibition,
DNA adduct) — so this is a new annotation of the resource, not a relabelling.

**Sourced, with primary citations verified against PubMed in this run,** for every
transformation where the class assignment is contestable:

- Cyclophosphamide → acrolein: Ludeman 1999, *Curr Pharm Des* 5(8):627–643,
  PMID 10469895. Dabbish et al. 2024, *J Comput Chem* 45(10):663–670,
  doi:10.1002/jcc.27280.
- Felbamate → atropaldehyde: Thompson, Kinter & Macdonald 1996,
  *Chem Res Toxicol* 9(8):1225–1229, doi:10.1021/tx9601566. Thompson et al. 1999,
  *Epilepsia* 40(6):769–776, doi:10.1111/j.1528-1157.1999.tb00777.x. (Also
  Thompson, Gulden & Macdonald 1997, *Chem Res Toxicol* 10(4):457–462,
  doi:10.1021/tx960205e, for the in vivo mercapturic acids.)
- Methoxyflurane → dichloroacetic acid: Kharasch et al. 2006, *Anesthesiology*
  105(4):737–745, doi:10.1097/00000542-200610000-00020.
- Leflunomide → teriflunomide: Kalgutkar et al. 2003, *Drug Metab Dispos*
  31(10):1240–1250, doi:10.1124/dmd.31.10.1240.

The remaining 13 are classified from the gold set's own `bioactivating_enzyme`
field plus the structures; those assignments are not contestable in a way that
would move a species across the within/outside boundary, and no new citation was
minted for them.

**Two of my own assignments were wrong and the primaries corrected them.** I had
leflunomide as a purely non-enzymatic ring opening; Kalgutkar shows CYP1A2
catalysis, so it is T6 (missing reaction type), not T4. I had methoxyflurane's
route as a geminal-difluoro collapse after O-demethylation inferred from the
structure; Kharasch establishes O-demethylation as the route and the co-release of
fluoride with DCAA, which supports the classification but by evidence, not by my
inference. Both corrections are recorded in the CSV's `mechanism_reference` field.

## Why this is not circular

The taxonomy was written **after** the hit/miss matrix had been inspected. That
makes the association in section (A) post hoc, and the permutation p-value for the
perfect ordinal concordance (1/85,680 = 1.2 × 10⁻⁵) measures how sharp the pattern
is, not how surprising it would have been prospectively. There is no held-out set:
structures exist for only 22 of the 46 gold-set entries, so the other 24 cannot be
run against any generator and give no validation.

What stops the finding from resting on that association is the **rule-vocabulary
test**, which uses no hit/miss data at all. For each of the five outside-vocabulary
species, enumeration was restarted from the literature-established proximal
metabolite and all 260 GLORYx rules applied exhaustively. Three species remain
unreachable from there (dichloroacetic acid, teriflunomide, benzene oxide), which
pins the gap to one named step per species. The other two are reachable, and
tracing the routes showed they are reached by a *different* chemistry than the
documented one — which is a stronger statement than the miss would have been.
That test is a mechanistic demonstration, not a correlation, and it is what should
carry the claim if any of this goes in the paper.

## My judgement on whether this belongs in the paper

**Yes for the mechanism part, with the statistics kept subordinate to it.**

What I would put in: the three-way separation of failure modes
(within-vocabulary / cost-limited-and-mechanism-infidelic / inexpressible), the
named missing step for each of the three inexpressible species, and the route
traces for cyclophosphamide and felbamate — above all that aldophosphamide, the
textbook proximal metabolite of cyclophosphamide, is absent from the exhaustive
depth-3 product space while acrolein is present in it. That is a chemical,
mechanistic statement about what these tools do and do not represent, it is
reproducible from files in the deposit, and it is the kind of claim CRT's scope
asks for. It also strengthens the existing title rather than competing with it:
the inputs that bound the model are not just incomplete, they are the wrong *kind*
of object — a product list, not a pathway.

What I would keep small or leave out: the p-values as a headline. 13/13 against 0/5
at n = 18 with one tool reaching significance, from a post-hoc taxonomy, is not a
result to lead with, and a reviewer who spots the post-hoc ordering will discount
it — rightly. One sentence reporting the association with the post-hoc label
attached, and the Fisher p for the rule set, is as far as I would push it. The
BioTransformer exception must appear in the same breath, not in a footnote.

What I would not claim: that this is a general taxonomy of bioactivation, that the
concentration would replicate at larger n, or that it predicts anything about the
24 gold-set entries with no structures. And the two depth-3 cases must not be
described as misses the rules "cannot" make — they can, at triple the candidate
set and by the wrong route, and that distinction is the interesting part.

## Null results and limits, stated plainly

- For **BioTransformer 3.0 the association does not hold** (p = 1.0). It is the one
  non-rule-based arm.
- **n = 18, and 5 in the outside group.** Every test here is at the edge of what
  such a table can support. The drug-level control (9/9 vs 0/4) is reassuring about
  clustering but is n = 13 compounds.
- The outside group is **5 species from 4 compounds**, one of which (benzene)
  contributes to both groups.
- Methanol is excluded from the deployed-GLORYx and MetabolEx arms and benzene from
  MetabolEx, exactly as in Runs 4 and 5; no cell was filled in by inference and
  "could not evaluate" is never counted as a miss.
- The leflunomide depth-5 bag hit the frontier cap, so that absence is a lower
  bound, as Run 2 already recorded.
- The gold set's 24 structureless entries were **not** classified. Doing so would
  have produced an unvalidated annotation and risked exactly the citation-from-memory
  error this project has hit twice.

---

## For the next Zenodo deposit

Zenodo v4 (10.5281/zenodo.24741121, published 2 December 2026, 49 files) carries Runs 1 to 3.
**Runs 4, 5 and 6 are not in any deposit.** Only Sambhaji can deposit, from his own machine;
this list is here so there is nothing to work out at the time. Keep the existing 49 files and
add the following, each under a folder named for its run. Paths are relative to
`/mnt/project-files/adme/`.

**run4/ — GLORYx as deployed (11 files).** Everything needed to reproduce the 6/17 figure
and the reproduction check.

    run4_summary.md            run4_results.csv           run4_full.py
    run4_raw_results.json      run4_repro_results.json    run4_job.json
    submit.py   poll.py   analyse.py   repro.py   repro.log

Leave out `probe.py`, which was interactive endpoint probing and reproduces nothing.

**run5/ — MetabolEx (10 files).** `mxclient.py` is the one that matters: it holds the retry
cycle that distinguishes a lost result frame from an empty answer, which is what stopped this
run reporting a false 0%.

    run5_summary.md     run5_results_a.csv    run5_analysis_a.txt
    mxclient.py         run5.py               run5_full.py
    run5_raw_a.json     run5_raw_b.json       run5_a.log            run5_b.log

Also include `run5_empty_a.json` and `verify_empty.py` if the four excluded rows are to be
auditable, which they should be, since the n = 14 denominator rests on them. Leave out
`dbg.py`, `probe5.py`, `tabledbg.py`, `recheck_empty.py`, `retest.py`, `recheck.log` and
`vs_deployed.py`: scratch work, superseded by the files above.

**run6/ — bioactivation classes and route fidelity (8 files).** All of it, except nothing.

    run6_summary.md                  run6_route_fidelity.md
    run6_classification.csv          run6_rule_vocabulary_test.csv
    run6_analysis.txt                run6_bioactivation_classes.py
    run6_route_trace_proximal.py     run6_route_trace_fromparent.py
    run6_depth_series.py

**Two things to fix in the deposit description while there.** It should say that Runs 4 and 5
measure two deployed tools on their developers' public services, and that Run 6 is a derived
analysis that recomputes nothing. And `run5_summary.md` as deposited in any earlier draft
names the MetabolEx paper's author as Beccari; the correct first author is **Lunghini**
(PMID 42630857), as the manuscript's reference list has it.

One caveat on reproducibility, worth stating in the description rather than discovering later:
the Run 4 and Run 5 numbers depend on services their authors host and may not be reproducible
if those services change or go away. The raw returns are deposited precisely so the measurement
survives the service. Run 6 depends on nothing but the deposited rule file and RDKit.
