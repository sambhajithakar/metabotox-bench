# Run 5 — MetabolEx, measured on its public server

Executed 2 December 2026. Harness: `mxclient.py` (client), `run5.py` (runner),
`run5_full.py` + `vs_deployed.py` (analysis), `recheck_empty.py` (classification of
unreadable rows). Raw: `run5_raw_a.json`. Per-species table: `run5_results_a.csv`.

## What was run

**MetabolEx** (Lunghini et al., *ACS Meas Sci Au* 2026, **6(4):998–1010**,
doi:10.1021/acsmeasuresciau.6c00019, PMID 42630857):
194 reaction SMIRKS plus machine-learning classifiers trained on 41,041 substrate–metabolite
pairs, with probabilistic filtering of the enumerated candidates. This is the second
deployed rule-plus-ML hybrid in the project, after GLORYx (Run 4).

- **Service:** `https://metabolex.exscalate.eu`, free, no account. Form POST to `/`, which
  redirects to `/build-graph?userid=N`; results are pushed over a WebSocket after
  `POST /start-polling`. No documented REST API — the route above was found by reading the
  page's own network traffic and is scriptable, so no browser clicking was needed.
- **Parameters:** all reaction classes enabled (the server default), **maximum level 1, 2 and
  3 run separately** so depth can be matched against the rule-set runs.
- All 22 gold-set parent structures at each of the three levels: 66 submissions.
- Submitter field sent as the generic string `research-benchmark`; no personal data was sent
  to the server.

## Conventions, identical to Runs 1, 2 and 4

- **The parent stays in the bag.** MetabolEx returns the parent as a node itself, but the
  convention is kept explicit so the parent-driven controls mean the same thing across runs.
- Matching by **full InChIKey** and by **skeleton** (first InChIKey block), via RDKit.
- **A tool failure is not a miss.** (Run 3's rule: a hit is sound, a miss is not.)

## The client bug that would have produced a false number

The server pushes a result **once per `/start-polling` call**. If the WebSocket subscription
has not registered server-side when that call is made, the frame is missed and **never
resent** — the socket stays open and silent. My first client hit this race on the very first
molecule: it reported paracetamol with **zero nodes**, one minute after I had seen NAPQI in
that same graph by hand.

Had the run not been gated on the paracetamol→NAPQI check, every molecule would have recorded
a plausible-looking **zero** and MetabolEx would have been written up at 0% coverage. The run
was killed after one row and the data discarded. The fix: a settle delay before triggering the
push, and a retry of the whole connect-subscribe-trigger cycle up to six times, with
**empty-after-every-retry recorded as a failed read rather than a measured absence**. One
submission needed four attempts, which confirms the race is real and not a one-off.

## Sanity gates — all pass, at every level

| Gate | L1 | L2 | L3 |
|---|---|---|---|
| paracetamol → NAPQI recovered | **PASS** | **PASS** | **PASS** |
| parent-driven controls recovered | **4/4** | **4/4** | **4/4** |

## Unreadable rows

Four of the 18 toxic-species rows never returned a readable network at any level: **methanol**
(1 species) and **benzene** (3 species). Every other molecule returned on the first or second
attempt, at all three levels.

Each of the 12 unreadable (row, level) pairs was **resubmitted fresh** and the *first* read
classified, to separate a genuine empty answer from a lost push frame. **All 12 came back
`answered_empty_network`: a well-formed graph containing zero nodes.**

That is the decisive detail. The server echoes the parent as a node for every substrate it
actually processes, so a graph with **not even the parent node** means the substrate was never
processed — the server reports this as an empty graph rather than as an error. It is a tool
failure, and it is persistent and deterministic rather than flaky: methanol and benzene behave
identically on fresh submission at all three levels, and no other molecule failed once.

Worth noting: **GLORYx also failed on methanol** (`incomplete_prediction_error`, Run 4). Two
independent tools cannot process it.

**They are therefore excluded, and the evaluable denominator is 14, not 18.** Both readings
are reported below rather than the flattering one.

**Cost: the benzene diagnostic case is unavailable for MetabolEx.** Run 4's sharpest
observation — that deployed GLORYx returns exactly one metabolite for benzene and so misses
hydroquinone and 1,4-benzoquinone — cannot be checked against this tool.

## Reproducibility

The **level-2 run was repeated in full** on fresh submissions. All 22 structures returned
**identical candidate sets** (same InChIKey sets, same ok/fail flags), including the same four
empty-graph rows: **22/22 identical**. The service is deterministic, so the figures below are
a property of the tool and not of one sampling of it.

Levels 1 and 3 were not independently repeated; level 2 is the level the headline number comes
from, and it is the one reproduced.

## Result

Coverage of mechanism-established toxic species, on the 14 MetabolEx could evaluate:

| Generator | Coverage | Mean candidate set |
|---|---|---|
| MetabolEx, max level 1 | 2/14 = 14.3% | 6.0 |
| **MetabolEx, max level 2** | **4/14 = 28.6%** | **10.4** |
| MetabolEx, max level 3 | 4/14 = 28.6% | 11.4 |
| GLORYx as deployed (Run 4) | 6/14 = 42.9% | 14.1 |
| GLORYx rule set, 2 applications, exhaustive (Run 2) | 10/14 = 71.4% | 177.9 |

MetabolEx **saturates at level 2**: level 3 enlarges the candidate set (10.4 → 11.4) and
recovers nothing further. Full-key and skeleton matching agree at every level.

On the pessimistic denominator — counting the four unreadable rows as zeros — MetabolEx is
4/18 = 22.2%. Neither reading changes any conclusion below.

## Finding 1 — the pattern generalises beyond GLORYx

**MetabolEx against the GLORYx rule set, same 14 species: 6 rules-only, 0 MetabolEx-only.
Strictly nested, one-directional, exact binomial two-sided p = 0.031** (identical at L2 and
L3; 8 vs 0, p = 0.0078 at L1).

Reached by exhaustive rule application and absent from MetabolEx's output:

| Parent | Toxic species |
|---|---|
| Valproic acid | 4-ene-valproic acid |
| Ifosfamide | chloroacetaldehyde |
| Terbinafine | TBF-A |
| Halothane | trifluoroacetyl chloride |
| Isoniazid | hydrazine |
| Isoniazid | acetylhydrazine |

This is the same shape as Run 4, in an **independent tool, by a different group, with a
different ML component and a different filtering scheme**. The claim that a deployed
prioritisation layer discards mechanism-established toxic species is therefore a pattern
across two tools, not an anecdote about one.

## Finding 2 — the two deployed tools are not interchangeable

**MetabolEx against GLORYx-as-deployed: 2 MetabolEx-only, 4 GLORYx-only, exact p = 0.69.**
Not nested, and not significant. MetabolEx uniquely reaches capecitabine→5-fluorouracil and
ethylene glycol→oxalic acid, the two species deployed GLORYx discards that the rules reach.

**Their union is 8/14 = 57.1%**, against 42.9% for the better single tool and 71.4% for the
rule set. Two deployed tools together recover 8 of the 10 species the rules reach.

This is a practical consequence the paper does not currently state: no single deployed
enumerator is adequate for mechanism-based attribution, and the deployed tools' errors are
substantially independent, so an ensemble of two recovers most of the gap to the rule-set
ceiling at a candidate-set cost (24.5 combined) far below exhaustive enumeration (177.9).

## What must not be claimed from Run 5

- **Not** a comparison with any published MetabolEx performance figure. That figure is recall
  against observed metabolites on a different population — the same invalid comparison as
  GLORYx's 77%, and it stays forbidden.
- **Not** any methanol or benzene result. The server returned nothing readable for them.
- **Not** that MetabolEx is worse than GLORYx. 4 vs 6 on n = 14 is not a significant
  difference (p = 0.69) and the two are non-nested.
- n = 14 evaluable, six discordant pairs carrying the p value against the rule set. State both.
- The union figure is a **post hoc** combination of two tools measured separately, not a
  prospective ensemble evaluation. Say so if it goes in.
