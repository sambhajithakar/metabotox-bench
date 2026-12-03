# Run 3 — BioTransformer 3.0 as a third, independent generator

Executed 10 November 2026, the day after the Toxicological Sciences desk rejection.

## What was run

BioTransformer 3.0 (`BioTransformer3.0_20230525.jar`, sha256
`c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5`), obtained from
`https://bitbucket.org/wishartlab/biotransformer3.0jar`. Invocation:
`-k pred -b allHuman -s 2`, one molecule per call.

Unlike Run 2, **this is the tool itself, not an expressive ceiling on its rule set.** The
number below is what BioTransformer actually proposes, not an upper bound.

Matching, exclusions and the recall denominator are the same routine as Runs 1 and 2. The
harness reproduced SyGMa at **7/18 = 38.9%** and the GLORYx rule set at **13/18 = 72.2%**,
both exactly as published in the submitted manuscript, before any new number was read off it.

Sanity gate: paracetamol → NAPQI, required to pass before any coverage number is printed.
It passed (53 products, NAPQI present).

## Result — and a serious caveat that came after it

**READ THIS BEFORE QUOTING ANY NUMBER BELOW.** BioTransformer emits a MySQL
`Connection refused` error on **every** molecule in this environment: it expects a local
database that is not present here. For most molecules this appears harmless — paracetamol
produced 475 error lines and still returned 197 products including NAPQI, so the file-based
prediction path works. But **methanol** produced no output file at all, and **isoniazid**
returned only 2 products and missed hydrazine, which both rule sets find and which is the
textbook bioactivation.

What was established while diagnosing this, on 10 Nov:

- The prediction knowledge base **is** present and file-based (`btkb/`, the same JSON set the
  separate `wishartlab/biotransformer` repository calls `database/`). Prediction does not
  require MySQL.
- The MySQL calls are therefore most likely metabolite-identification or annotation lookups
  against BioTransformerDB, not prediction. The tool's own code comments show these
  exceptions being caught deliberately.
- The knowledge base does contain hydrolysis chemistry (260 mentions in
  `metabolicReactions.json`), so isoniazid → hydrazine is not obviously out of scope, which
  is what makes that particular miss hard to interpret.

So the errors are **probably** cosmetic for `-k pred`. Probably is not good enough to publish
a number. I cannot prove the database failure never suppresses a product. Therefore:

- **Every BioTransformer *miss* in this run is provisional.**
- **The aggregate coverage figure is a lower bound, not a measurement.** It is recorded here
  only so the run is reproducible, and it must not be quoted as BioTransformer's performance.
- **Hits remain trustworthy.** A missing database cannot invent a product.

| generator | coverage (n = 17) |
|---|---|
| SyGMa, p1=2 p2=1 | 7/17 = 41.2% |
| GLORYx rule set, 2 applications | 12/17 = 70.6% |
| BioTransformer 3.0, 2 steps | 5/17 = 29.4% — **LOWER BOUND ONLY, do not quote** |
| union of all three | 13/17 = 76.5% — **depends on the above, do not quote** |

An earlier version of this file presented these as measurements and drew a "clean inversion"
conclusion from BioTransformer's misses on hydroquinone and 1,4-benzoquinone. **That
conclusion is withdrawn**, because it rested on misses.

## The finding that matters: benzene oxide

**BioTransformer recovers benzene oxide, which both rule sets miss at every depth
enumerated.** Verified directly: for benzene it returns `WDFZWSZNOFELJY` (benzene oxide) at
step budgets 1, 2 and 3 alike.

**This finding survives the database caveat above**, because a database that will not connect
cannot cause a product to appear. It is the one result from this run that can be quoted.

Re-verified 10 Nov 2026 with a dedicated log, `run3_benzene_oxide_verification.md`, so the
claim rests on a file rather than on a console session. Jar checksum matched the expected
value; exit code 0 at each budget; every product returned is listed in that log:

| step budget | products | benzene oxide (full InChIKey) |
|---|---|---|
| 1 | 1 | True |
| 2 | 3 | True |
| 3 | 6 | True |

At one step the single product returned is benzene oxide itself, which places arene
epoxidation in that knowledge base as a first-generation transformation. **That one product
is all it returned is still an absence statement about the rest, so it is not quoted as
such** — only the presence of benzene oxide at each budget is.

In the same runs BioTransformer did not return phenol, hydroquinone or 1,4-benzoquinone,
which would make it the exact inverse of the rule sets. **That part is NOT safe to claim**,
because those are absences and absences are exactly what the database failure may be
producing. It needs re-testing against a correctly configured BioTransformer.

**This narrows a claim in the submitted manuscript.** The sections "The irreducible residue,
and why it is irreducible" and "Why three species resist every rule set" present
stepping-over-transient-intermediates as a structural property of rule-based enumeration.
It is not. It is a property of *those two* rule sets. An independent knowledge base encodes
arene epoxidation explicitly and stops there.

The mechanism the manuscript proposed is nevertheless confirmed, and more sharply than
before: a knowledge base curated to reproduce *observed, isolable* metabolites skips the
transient intermediate, and one curated around transformations retains it. BioTransformer
behaves as the manuscript predicted a transformation-trained enumerator would.

## Apparently missed by all three (provisional for BioTransformer)

- cyclophosphamide → acrolein
- felbamate → atropaldehyde
- methoxyflurane → dichloroacetic acid
- leflunomide → teriflunomide

For SyGMa and the GLORYx rules these are solid. For BioTransformer they inherit the database
caveat and must be re-checked.

## The independence argument is now verified

"178 of GLORYx's 260 rules derive from SyGMa" is **confirmed from the rule file itself**, not
estimated: `gloryx_reactionrules.csv` carries a `Rule source` column reading SyGMa 178,
GLORY 73, Current work 9, total 260. This is the authors' own annotation, and it is a better
source than the paper's prose. The claim that the two generators are not independent stands.

## Open items before any of this is written up

1. **Fix BioTransformer's database, or re-run on the public BioTransformer web server**, and
   only then report coverage or any miss. Until that is done the only quotable result from
   this run is the benzene oxide hit.
2. Methanol remains unevaluable here; methanol → formate was one of Run 1's documented
   small-substrate failures, so its loss is not cosmetic.
3. The manuscript text must be corrected before resubmission anywhere. The benzene oxide
   result alone is enough to require that.

Files: `run3_results_s2.csv` (per-row), `run3_three_generator_comparison.csv` (three
generators side by side on the manuscript's 18 rows), `run3_biotransformer_recall.py`.
