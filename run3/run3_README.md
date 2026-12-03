# Run 3 — BioTransformer 3.0 as a third, independent generator

Added to the MetaboTox-Bench deposit after version 3. Executed 10 November 2026.

## Read this before quoting any number from Run 3

BioTransformer 3.0 was run here as the tool itself, not as an expressive ceiling on a rule
set. **Its overall coverage number in this run is not usable as a measurement.** The public
BioTransformer distribution ships no database: the tool emits a MySQL `Connection refused`
error on every input in this environment. Prediction itself is file-based and appears to
survive this — paracetamol returned 197 products including NAPQI — but **methanol produced
no output at all** and **isoniazid returned only 2 products and missed hydrazine**, which
both rule sets find.

Therefore, for this run:

- **A hit is sound.** A database that will not connect cannot cause a product to appear.
- **A miss is not sound.** Every BioTransformer miss recorded here is provisional.
- **The aggregate coverage figure (5/17) is a lower bound, never a measurement**, and is
  recorded only so the run is reproducible. It must not be quoted as BioTransformer's
  performance, and neither may the union figure that depends on it.

An earlier draft of the summary drew a "clean inversion" conclusion from BioTransformer's
misses on hydroquinone and 1,4-benzoquinone. That conclusion was withdrawn the same day,
because it rested on absences.

## The one quotable result: benzene oxide

**BioTransformer 3.0 returns benzene oxide from benzene, at step budgets 1, 2 and 3 alike** —
a species both SyGMa and the GLORYx reaction rule set miss at every depth enumerated in
Runs 1 and 2. This is a presence, so it survives the caveat above. It is logged product by
product, with the jar checksum and exit code at each budget, in
`run3_benzene_oxide_verification.md`.

At one step the single product returned is benzene oxide itself, which places arene
epoxidation in that knowledge base as a first-generation transformation. That only one
product was returned is itself an absence statement about the rest, and is not claimed.

This narrows, rather than overturns, the mechanism reported in the associated article:
stepping over a transient intermediate is a property of those two rule sets, not of
rule-based enumeration as such. A knowledge base curated to reproduce observed, isolable
metabolites skips the transient intermediate; one curated around transformations retains it.

## Harness validity

The Run 3 harness reproduced SyGMa at 7/18 = 38.9% and the GLORYx rule set at 13/18 = 72.2%,
both exactly as reported in the associated article, before any new number was read from it.
Matching, exclusions and the recall denominator are the same routine as Runs 1 and 2.
Sanity gate: paracetamol must return NAPQI before any coverage number is printed. It passed.

## What would close this out

Fix the BioTransformer database, or re-run against the public BioTransformer web server, and
only then report coverage or any individual miss. Methanol remains unevaluable here.

## Files

| file | what it is |
|---|---|
| `run3_summary.md` | full write-up, including the withdrawn claim and its reasons |
| `run3_benzene_oxide_verification.md` | dedicated verification log for the benzene oxide result |
| `run3_biotransformer_recall.py` | the coverage harness |
| `run3_verify_benzene_oxide.py` | the verification script |
| `run3_results_s2.csv` | per-entry results at a 2-step budget |
| `run3_three_generator_comparison.csv` | SyGMa, GLORYx rules and BioTransformer side by side on the article's 18 rows |

Tool: `BioTransformer3.0_20230525.jar`, sha256
`c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5`, from
`https://bitbucket.org/wishartlab/biotransformer3.0jar`.
Invocation: `-k pred -b allHuman -s 2`, one molecule per call.

BioTransformer is third-party software and is not redistributed in this deposit; only the
harness, the logs and the results are. Those are MIT, as the deposit `LICENSE` states.
