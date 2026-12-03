# Run 4 — GLORYx as deployed, measured on the NERDD server

Executed 2 December 2026. Harness: `submit.py`, `poll.py`, `run4_full.py` (`analyse.py` is
the first-pass schema probe). Raw: `run4_raw_results.json`, `run4_repro_results.json`.
Per-species table: `run4_results.csv`. Reproduction log: `repro.log`.

## What was run, and why it could be run at all

Runs 1–3 could not run GLORYx: the source repository
(`github.com/christinadebruynkops/gloryx`) does not bundle the FAME 3 site-of-metabolism
models, which must be requested from the FAME 3 authors. Runs 1–3 therefore measured the
**GLORYx reaction rule set** applied exhaustively, which is an upper bound on GLORYx.

The authors operate a public server that runs the complete tool:

- **Endpoint:** `https://nerdd.univie.ac.at/api/gloryx/jobs` (NERDD platform, COMP3D group,
  University of Vienna). Unauthenticated REST API, documented at
  `nerdd.univie.ac.at/gloryx/api`.
- **Maximum job size:** 4000 molecules. Free for non-commercial research; for-profit use
  requires a commercial licence.
- **Parameters used:** `metabolism_phase=phase_1_and_2` (the server's default recommended
  mode), all 22 gold-set parent structures submitted as a single POST job.
- **Platform reference:** Hirte, Scholz & Kirchmair 2025, doi:10.26434/chemrxiv-2025-thhkd.
  **Tool reference:** de Bruyn Kops, Šícho, Mazzolari & Kirchmair 2020, *Chem Res Toxicol*
  34(2):286–299, doi:10.1021/acs.chemrestox.0c00224.
- Job ids: `aabc347e-0ac9-4e5f-851f-423faabbfe15` (primary),
  `c744f2bb-7ff6-46c2-af8a-f65cd0e90fcf` (reproduction).

So this is GLORYx **as its authors distribute it**: FAME 3 site-of-metabolism prediction,
reaction rules, priority scoring and filtering, all included. 343 result records returned,
mean candidate set 14.1 — against 177.9 for the exhaustive rule set at two applications.

## Conventions, identical to Runs 1 and 2

- **The parent stays in the bag.** GLORYx returns metabolites only. Omitting the parent
  fails all four parent-driven controls by construction; that error was made in the first
  pass here and caught. (Run 2, trap 2.)
- Matching by **full InChIKey** and by **skeleton** (first InChIKey block), via RDKit.
- **A tool error is not a miss.** (The Run 3 BioTransformer rule: a hit is sound, a miss is
  not.)

## Sanity gates — both pass

| Gate | Result |
|---|---|
| paracetamol → NAPQI recovered (Run 2 trap 1) | **PASS** |
| 4 parent-driven controls recovered | **4/4** |

## Tool failure, excluded

**Methanol: `incomplete_prediction_error`, "The model couldn't process the molecule."**
Resubmitted alone: same error, no metabolite returned. The failure is **persistent, not
transient**, so methanol is excluded and the evaluable denominator is **17, not 18**.

## Reproducibility

The identical job resubmitted returned 343 records with **byte-identical candidate sets for
all 22 structures** (`IDENTICAL bags: True`). The server is deterministic.

## Result

| Generator | Coverage | Mean candidate set |
|---|---|---|
| **GLORYx as deployed** (FAME 3 SoM + priority scoring) | **6/17 = 35.3%** | **14.1** |
| GLORYx rule set, 2 applications, exhaustive (Run 2) | 12/17 = 70.6% | 177.9 |
| SyGMa default p1=2, p2=1 (Run 1) | 7/18 = 38.9% | 82 |

**The deployed tool reaches half of what its own rule set can express.** Six toxic species
are reachable by the rules and absent from the tool's output; **zero** go the other way.
Strictly nested, one-directional, exact binomial (McNemar) **two-sided p = 0.031**.

Discarded by the prioritisation layer:

| Parent | Toxic species | Rule set, 2 applications | As deployed |
|---|---|---|---|
| Isoniazid | hydrazine | hit | miss |
| Isoniazid | acetylhydrazine | hit | miss |
| Capecitabine | 5-fluorouracil (via 5'-DFUR) | hit | miss |
| Ethylene glycol | oxalic acid | hit | miss |
| Benzene | hydroquinone | hit | miss |
| Benzene | 1,4-benzoquinone | hit | miss |

**Benzene is again the diagnostic case, more sharply than before.** The deployed tool
returns **exactly one metabolite** for benzene, so it misses benzene oxide (which the rules
also miss) *and* hydroquinone and 1,4-benzoquinone (which the rules reach at two
applications).

## Interpretation

The learned component does not merely inherit the rule set's ceiling — it falls below it, in
one direction only. Site-of-metabolism prediction and priority scoring remove half the
mechanism-established toxic species that the rules could reach.

**Which term this separates, stated precisely.** It separates the **realization** term:
rule-set expressiveness 70.6% against deployed realisation 35.3%, the difference being the
tool's site-of-metabolism and priority layers. It does **not** separate the **population**
term — mechanism-established toxic species against observed metabolites — because 35.3%
still cannot be set beside GLORYx's published 77%. That comparison is as unavailable as it
was before Run 4. An earlier draft of this summary said Run 4 separated "a term the
manuscript states is not separable" without saying which, which read as the population term
and was wrong.

It also tempers the cheapest-lever result: the rule set's 27.8-point advantage over SyGMa at
matched cost stands, but **no deployed tool delivers it**. GLORYx as shipped (35.3%, 14
candidates) and SyGMa as shipped (38.9%, 82 candidates) sit close to each other and near
half the rule set's reach.

## What must not be claimed from Run 4

- **Not** that GLORYx underperforms its published 77%. That comparison is invalid and
  remains forbidden: 77% is recall against observed metabolites on a different population.
- **Not** any methanol result. The server failed on it, twice.
- **Not** that the rule sets cover benzene. They do not, and now neither does the tool.
- n = 17 evaluable and six discordant pairs carry the p value. State both.
