# Run 7 — every arm re-measured on the expanded gold set

3 December 2026. Sambhaji chose to re-measure before submitting, on a decision card, with
the risk already stated to him: every coverage number changes and they might come out
weaker. This file reports what came out. One thing did come out weaker, and it is in §5.

All five arms are complete. Canonical printed output: `run7_analysis.txt`.

Files: `run7_build_structures.py` → `run7_structures.csv` (the table every arm reads),
`run7_arm1_sygma.csv`, `run7_arm2_gloryx_rules_d2.csv`,
`run7_arm3_biotransformer_s2.csv`, `run7_arm4_raw_results.json`,
`run7_arm5_raw_a.json`, `run7_analysis.py` → `run7_results.csv` and
`run7_analysis.txt`.

---

## 1. What is being measured, and the denominator

36 rows: the 22 structure rows from Run 1 carried through **unchanged**, plus the 14
structured rows from the December expansion (`../expansion_dec2026/`).

| | n |
|---|---|
| rows | 36 |
| parent-driven controls (recall not applicable) | 4 |
| transformation rows | 32 |
| excluded from the measured denominator, with reason | 2 |
| **measured denominator** | **30**  (18 old + 12 new) |

The two exclusions are dichloromethane → carbon monoxide and arsenite → MMA(III), on the
ground that the product is outside what any organic metabolite enumerator represents. That
was my judgement when the expansion was written, and in this run **three independent tools
agreed with it without being asked**: SyGMa raised `ZeroDivisionError` on the arsenite
parent, the NERDD server refused it with *"Molecule contains invalid elements As"*, and
BioTransformer refused it with *"The molecule is not organic."* MetabolEx returned a graph
with no nodes for it. An exclusion four tools independently insist on is not a judgement
call any more.

## 2. Reproduction checks, and one real reproducibility finding

The n = 18 subset of this run must reproduce the published numbers, or nothing else here is
believable. The analysis script checks this first and exits non-zero on a mismatch.

| | this run | published | |
|---|---|---|---|
| Run 1 SyGMa, n = 18 | 7/18 | 7/18 | MATCH |
| Run 2 GLORYx rules d2, n = 18 | 13/18 | 13/18 | MATCH |
| Run 4 GLORYx as deployed, n = 17 | 6/17 | 6/17 | MATCH |
| Run 5 MetabolEx L2, n = 14 | 4/14 | 4/14 | MATCH |

All four match, and each reproduces its own exclusion set exactly: methanol alone for
deployed GLORYx, with the same `incomplete_prediction_error`; methanol and the three benzene
entries for MetabolEx. Nothing had to be adjusted to make these agree.

**The finding: a patch-level RDKit upgrade changes the GLORYx rule set's measured
coverage.** On the first pass, Run 2's number would not reproduce — 12/18 against the
published 13/18. The diff is one row, **capecitabine → 5-fluorouracil**, hit under the
original environment and missed under the current one, with the exhaustive candidate set
changing size from 876 to 841.

Run 2 was executed under **RDKit 2026.09.1** (recorded in `run2_summary.md`); a fresh
install in this container gives **2026.09.3**. Pinning 2026.09.1 in a separate environment
and re-running the unchanged harness restored both the hit and the bag size exactly. The
cause is established by experiment, not inferred.

Two things follow, pointing in different directions:

- **For this run:** every arm has been re-run under pinned RDKit 2026.09.1, so Run 7 is
  measured in the same environment as Runs 1–5 and the comparison is sound. The
  2026.09.3 outputs are kept beside them as `*_rdkit2026093.csv` rather than deleted.
- **For the paper:** the GLORYx rule-set ceiling is sensitive to the patch version of the
  cheminformatics toolkit underneath it. This belongs in the limitations, because it is a
  property of the measurement a reader could otherwise discover the hard way. **It cuts
  against the rule set:** the published 72.2% is the higher of the two readings.

The sensitivity is specific to the arm where RDKit **generates** products. SyGMa (its own
engine) and BioTransformer (Java) gave byte-identical results under both RDKit versions;
only the harness that applies 260 SMIRKS through RDKit moved.

## 3. Coverage

Old cohort reported beside new, so the expansion is visible as an expansion. Both matching
rules are given because, unlike at n = 18, they now differ — see §4.

**Full InChIKey**

| arm | n = 18 cohort | new rows | combined (measured) | mean bag |
|---|---|---|---|---|
| SyGMa default | 7/18 = 38.9% | 5/12 = 41.7% | **12/30 = 40.0%** | 134 |
| GLORYx rule set, exhaustive d2 (upper bound) | 13/18 = 72.2% | 7/12 = 58.3% | **20/30 = 66.7%** | 217 |
| BioTransformer 3.0, 2 steps | 5/17 = 29.4% | 5/11 = 45.5% | **10/28 = 35.7%** | 36 |
| GLORYx as deployed (NERDD) | 6/17 = 35.3% | 5/12 = 41.7% | **11/29 = 37.9%** | 15.6 |
| MetabolEx, level 2 | 4/14 = 28.6% | 7/12 = 58.3% | **11/26 = 42.3%** | 11.4 |

**Skeleton InChIKey** (stereochemistry ignored)

| arm | n = 18 cohort | new rows | combined (measured) |
|---|---|---|---|
| SyGMa default | 7/18 = 38.9% | 7/12 = 58.3% | **14/30 = 46.7%** |
| GLORYx rule set, exhaustive d2 | 13/18 = 72.2% | 10/12 = 83.3% | **23/30 = 76.7%** |
| BioTransformer 3.0, 2 steps | 5/17 = 29.4% | 7/11 = 63.6% | **12/28 = 42.9%** |
| GLORYx as deployed | 6/17 = 35.3% | 8/12 = 66.7% | **14/29 = 48.3%** |
| MetabolEx, level 2 | 4/14 = 28.6% | 8/12 = 66.7% | **12/26 = 46.2%** |

**BioTransformer's misses remain unsound** and its coverage figure is still a lower bound,
not a measurement, for the reason given in `run3_README.md`: the public distribution ships
no database and the tool emits a MySQL connection error on every input. Nothing about the
expansion changes that. Its hits are sound, and it still returns benzene oxide.

The honest reading of the new-rows column: **the expansion is not uniformly harder, and for
the deployed tools it is easier.** The GLORYx rule set does worse on the new rows (58.3%
against 72.2%) while every other arm does better, MetabolEx markedly so (58.3% against
28.6%). The new rows are classical industrial and small-molecule substrates, which is
closer to what a deployed service is tuned for. Combined coverage therefore moves by only a
few points for most arms while MetabolEx's rises by 14. None of this is a stacked deck in
either direction and none of it should be presented as a vindication.

## 4. The matching rule now decides a result, which it did not before

At n = 18, full-key and skeleton coverage were identical for every arm at every setting, and
the paper says so. **That is no longer true.** Every arm now gains on skeleton matching, by
two to three entries. Three rows drive it for the GLORYx rule set: pulegone → menthofuran,
flucloxacillin → 5′-hydroxymethylflucloxacillin, and tramadol → O-desmethyltramadol. In each
the rule set generates the right constitution and not the recorded stereoisomer.

This matters beyond the coverage figures, because for exactly one pair it changes a
significance verdict (§5). The analysis script now runs the full discordance analysis under
both rules and prints a section naming any pair whose nesting or significance depends on
which rule is used; it found exactly one.

The paper's Limitations paragraph asserting that the choice "affects no number reported
here" is falsified and must be rewritten rather than extended.

## 5. The central claim: one half stronger, one half weaker

**Stronger — and this is the claim the title rests on. GLORYx rule set vs GLORYx as
deployed**, on the 29 rows both evaluated: **8 reached by the rule set and not by the
deployed tool, 0 the other way.** Strictly nested, exact binomial (McNemar) two-sided
**p = 0.0078**, under both matching rules. At n = 18 this was 6 versus 0 at p = 0.031. The
direction is unchanged, the nesting still perfect, the significance better. Two of the eight
are new rows (diethylene glycol → diglycolic acid; 2-hexanone → 2,5-hexanedione).

Stated at the narrowest: this separates the **realization** term — what the rule vocabulary
can express, 66.7%, against what the deployed pipeline delivers, 37.9%, the difference being
the site-of-metabolism and scoring filter. It does **not** separate the population term. I
got that wrong once about Run 4 and it is not being reintroduced here.

**Also new and clean: SyGMa is strictly nested inside the GLORYx rule set**, 0 versus 8,
**p = 0.0078**. At n = 18 that comparison was not significant.

**Weaker — the cross-tool nesting does not survive, and the abstract is now wrong.**
Run 5 reported that MetabolEx discarded six species the GLORYx rule set proposed and added
none, strictly nested, p = 0.031, and the abstract states the "adding none" for both
deployed tools. At n = 26:

| matching rule | rules-only | MetabolEx-only | p | nested? |
|---|---|---|---|---|
| skeleton InChIKey | 8 | 0 | 0.0078 | yes |
| full InChIKey | 8 | 2 | 0.1094 | **no** |

The two MetabolEx-only entries are flucloxacillin → 5′-hydroxymethylflucloxacillin and
tramadol → O-desmethyltramadol — the same two stereochemistry rows from §4, where the rule
set reaches the constitution but not the recorded stereoisomer. So the loss is not MetabolEx
reaching chemistry the GLORYx rules cannot write; it is MetabolEx returning the stereoisomer
of record where the rule engine does not set stereochemistry.

That is a narrower and more defensible claim than Run 5's, and it must replace it rather
than sit beside it. Three consequences, all of which belong in the manuscript:

1. **"Adding none" is false for MetabolEx on full keys at n = 26** and cannot stay in the
   abstract as an unqualified claim for both tools. It holds without qualification for
   GLORYx-deployed, which is the within-lineage comparison and the one the title needs.
2. The honest general statement is that **the one-directional loss is established within a
   lineage** (GLORYx's own rules versus GLORYx's own deployed pipeline) and holds
   cross-tool only on constitution, not on stereochemistry.
3. Both readings go in the same breath. Reporting only the skeleton reading would be
   choosing the favourable rule after seeing the answer.

Two further pairs, unchanged in substance: the rule set beats BioTransformer 10 to 1
(p = 0.0117), which **must not be quoted** because nine of the ten depend on BioTransformer
absences that are not sound — the one sound cell is the reverse one, benzene oxide. And
BioTransformer versus deployed GLORYx is 2 versus 3, p = 1.0, non-nested, still the null it
was.

## 6. The two-parent pair — the sharpest new result

The expansion deliberately added a second parent for one toxic species: **n-hexane and
2-hexanone both give 2,5-hexanedione**. The gold set had never had such a pair for a
metabolite-driven row. Its purpose was to separate two failure modes a single parent
conflates — *the vocabulary cannot write this structure* versus *the structure cannot be
reached from this scaffold within the budget*.

| arm | from n-hexane | from 2-hexanone |
|---|---|---|
| SyGMa default | **miss** | hit |
| GLORYx rule set, exhaustive d2 | **miss** | hit |
| BioTransformer 3.0, 2 steps | **miss** | hit |
| MetabolEx, level 2 | **miss** | hit |
| GLORYx as deployed | **miss** | **miss** |

Four arms of five reach 2,5-hexanedione from 2-hexanone and miss it from n-hexane. Each hit
proves the species is **expressible** by that vocabulary, so each n-hexane miss is a
statement about **reach within the allowed budget**, not about expressiveness: 2-hexanone is
two enzymatic steps from the species and n-hexane four, and the matched budget is two.

This sharpens how Run 6's taxonomy should be read. Run 6 split the misses into
within-vocabulary and outside-vocabulary and found the outside group unreachable at every
depth. The hexacarbon pair adds a third, cleanly demonstrated category: **inside the
vocabulary, outside the budget** — and unlike the cyclophosphamide and felbamate depth-3
cases, the distinction is here proved by a positive control on the same species rather than
inferred from a depth series. It is the one place in the benchmark where the two separate
directly.

Deployed GLORYx missing it from *both* parents is consistent with §5: the filter discards
the species even where the rules reach it.

## 7. MetabolEx: the push-once trap recurred, harder, and the Run 5 harness was marginal

Measured at level 2 as in Run 5, driven by `run5/mxclient.py` **unchanged**. That client is
reused rather than reimplemented because the server pushes each result once per
`/start-polling` call and never resends, so a lost frame is indistinguishable from an empty
answer unless the client checks.

The first pass left 13 of 36 rows without a graph, in the two classes `mxclient` separates:

- **`answered_empty_network`, 5 rows** — methanol, the three benzene entries, arsenite. A
  well-formed graph with no nodes at all, not even the parent. The server echoes the parent
  for every substrate it processes, so this means the substrate was never processed. This is
  Run 5's exclusion class and it reproduces exactly.
- **`no_frame_received`, 8 rows** — no frame at all within six attempts. A transport
  failure, not an answer.

The first pass contained its own proof of which was which: **rows 11 and 12 submit the
identical parent SMILES `OCCO`** (ethylene glycol, two toxic species), and row 11 returned a
7-node graph while row 12 returned no frame. One input cannot be both processable and not,
so the difference is the channel.

Retrying only that class with a longer wait and more attempts (120 s × 10 rather than
60 s × 6) recovered **8 of 8**, every one, including capecitabine and ethylene glycol →
oxalic acid. `run7_arm5_retry.py`; the first-pass store is kept as
`run7_arm5_raw_a_firstpass.json`.

**Two findings, and the second is uncomfortable.** First, the trap is worse than Run 5
recorded: it struck 8 of 36 rows rather than occasionally, and the six-attempt, 60-second
harness Run 5 used was **marginal rather than sufficient**. Second, and this is the
uncomfortable part: had this run reported the first pass, MetabolEx's Run 5 reproduction
would have come out at 2/10 against the published 4/14, and the two rows that vanished —
capecitabine → 5-FU and ethylene glycol → oxalic acid — are **precisely the two
MetabolEx-only uniques that carry Run 5's second finding**. A transport failure would have
appeared as that finding's collapse. It did not collapse; it was never tested.

The defence held because the harness classifies rather than scores, and because the run was
gated on reproducing a published number. Both are worth saying in the paper: the gate is
what caught it, and a number from a push-based service should not be believed without one.

## 8. What this does and does not license

Nothing here has been written into the manuscript yet. When it is:

- The realization-term result strengthens and the title's claim is unaffected.
- The abstract's "adding none ... (p = 0.031 each)" must be corrected — it is false for
  MetabolEx on full keys at n = 26.
- The Limitations paragraph on InChIKey matching is falsified and needs rewriting.
- The RDKit patch-version sensitivity is a new limitation and goes in, against us.
- "One entry is 5.6 points" becomes 3.3 at n = 30; "coverage is measured on 18 of 46
  entries" becomes 30 of 63.
- Three new tissue labels — `bile_duct`, `oesophagus`, `peripheral_nerve` — are now carried
  by measured rows and still need folding into the organ ontology.

---

## For the next Zenodo deposit

Zenodo v5 (10.5281/zenodo.24791250, 3 December 2026, 81 files) carries Runs 1–6. **Run 7 is
not in any deposit.** Add a `run7/` folder with the following; paths are relative to
`/mnt/project-files/adme/`.

**run7/ — re-measurement on the expanded set (25 files).** This is exactly the file set now
in the repository at `github.com/sambhajithakar/metabotox-bench`, so the deposit can be taken
from there rather than reassembled.

    run7_summary.md                       run7_analysis.py
    run7_analysis.txt                     run7_build_structures.py
    run7_structures.csv                   run7_results.csv
    run7_arm1_sygma.csv                   run7_arm2_gloryx_rules_d2.csv
    run7_arm3_biotransformer_s2.csv       run7_arm4_submit.py
    run7_arm4_fetch.py                    run7_arm4_job.json
    run7_arm4_raw_results.json            run7_arm5_metabolex.py
    run7_arm5_retry.py                    run7_arm5_raw_a.json
    run7_arm5_raw_a_firstpass.json        run7_arm1_pinned.log
    run7_arm2_d2_pinned.log                run7_arm3_pinned.log
    run7_arm5_a.log                       run7_arm5_retry.log
    run7_arm1_sygma_rdkit2026093.csv      run7_arm2_gloryx_rules_d2_rdkit2026093.csv
    run7_arm3_biotransformer_s2_rdkit2026093.csv

Three of those files are not routine and must not be dropped as noise. The three
`*_rdkit2026093.csv` files are the evidence for §2, and the only record that the RDKit
sensitivity was found and pinned rather than papered over; a reader who cannot see both
toolkit versions has to take §2 on trust. `run7_arm5_raw_a_firstpass.json` plays the same role
for §7 — without it there is no evidence that the eight recovered rows were ever lost.

Also deposit the December expansion folder, which Run 7's denominator depends on:

    expansion_dec2026/INCLUSION_CRITERIA.md      expansion_dec2026/EXPANSION_MEMO.md
    expansion_dec2026/build_candidates.py        expansion_dec2026/route_a_records.tsv
    expansion_dec2026/gold_set_candidates_v0.4.csv
    expansion_dec2026/negative_species_distractors.csv
    expansion_dec2026/MENTHOFURAN_NAME_ERROR.md

**Three things for the deposit description.** It must say that Run 7 re-measures all arms on
the expanded set; that the environment is pinned to RDKit 2026.09.1 because a later patch
version does not reproduce the Run 2 number; and that BioTransformer's coverage figure
remains a lower bound rather than a measurement, at both n — the Run 3 caveat does not lapse
because the set got bigger.
