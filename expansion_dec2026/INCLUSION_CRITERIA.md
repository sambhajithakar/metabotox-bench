# MetaboTox-Bench — operational inclusion criteria for gold-set expansion

3 December 2026. Written **before** the search for new entries, so that the expansion cannot
be read as having been fitted to whatever turned up.

The gold set's published criterion (README §2) is one sentence: *"A drug enters only if the
toxic species, the bioactivating step, and the affected organ are each established in the
toxicology literature well enough to act as ground truth."* That sentence selected the
existing 46 rows, but it is not operational — "well enough" is not a test anyone else could
apply, and it does not say what counts as established, in which species, or what happens
when a structure cannot be found. The six rules below are an attempt to write down what the
existing 18 evaluable rows actually satisfy, in a form that admits or rejects a candidate
without further judgement.

Two consequences are deliberate. First, these rules are **stricter** than the sentence they
replace, in one specific way (C2, human relevance), and that strictness is the point: an
expansion that loosened the criteria to grow *n* would be worth nothing. Second, applying
them rejects several of the most famous bioactivation cases in toxicology — bromobenzene,
thioacetamide, 4-ipomeanol, carbon tetrachloride, 2-butoxyethanol — because their organ
injury is established in rodents and not in people. Those rejections are recorded with their
reasons rather than quietly dropped.

---

## C1 — Mechanism, in a citation retrieved in this run

The causal chain *parent → named toxic species → named organ injury* must be asserted in at
least one peer-reviewed primary study or authoritative review that is indexed in PubMed and
whose metadata I retrieved during this expansion.

The evidence must be mechanistic, meaning at least one of:

- the species is identified analytically in a relevant human matrix or human-derived system;
- the species is administered or purified and reproduces the injury, or its formation is
  blocked and the injury is attenuated;
- a human biomarker (protein or DNA adduct, autoantibody against an alkylated target)
  links the species to exposed or injured people.

A correlation between parent exposure and toxicity, with the metabolite named only as a
plausible intermediate, does **not** satisfy C1. Nor does a review that cites no study making
the attribution.

## C2 — Human relevance (the new, strict rule)

The organ injury must be documented **in humans** — clinical cases, a poisoning series, an
occupational cohort, a regulatory withdrawal, or an epidemiological association with a
mechanistic human-tissue link. A species whose injury is established only in rodents is
recorded in the **annex**, not the primary set, and is excluded from any tool measurement.

This rule is what the existing set already satisfies, implicitly: every one of the 18
evaluable transformations concerns a human drug or a human poisoning. Writing it down stops
the expansion from reaching for the rodent bioactivation canon, which is far larger, far
better characterised, and would roughly double *n* at the cost of changing what the
benchmark measures.

The rule also runs the other way, and that is its value: in at least one case
(2-butoxyethanol → butoxyacetic acid) a primary study states that human erythrocytes do
**not** show the rat effect. The candidate fails on its own cited evidence, which is a
cleaner exclusion than any judgement of mine.

## C3 — Structure, by one of the two auditable routes

The toxic species must have a single definable covalent structure obtainable by one of the
two routes already used in this project (`run1/run1_README.md` §3, and the protocol note in
project memory):

- **Route A** — a public structure record giving both SMILES and InChIKey, with the InChIKey
  recomputed from the SMILES with RDKit and compared. Agreement rules out transcription error
  in either field.
- **Route B** — OPSIN, a deterministic IUPAC-name parser, applied to the name as curated.

Transient and charged species are admissible — the set already contains NAPQI, benzene oxide
and a nitrenium ion. What is not admissible is an ill-defined collective ("reactive nitrogen
species", "nitroreduction products"): those stay as text in the mechanism column and the row
is flagged `structure_unavailable`, exactly as the existing set does for its 24 structureless
entries. A flagged row still counts as a gold-set entry and is still excluded from the
denominator of any generator measurement, so flagging it costs nothing and hides nothing.

Writing the SMILES from chemical knowledge is not a route. This is the rule that caught
terbinafine's TBF-A in v0.3, and it is the rule most likely to catch the next error.

## C4 — A named organ

The injury must be attributed to at least one specific organ or tissue. The set's existing
vocabulary is used unchanged (liver, kidney, bone_marrow, bladder, erythrocyte, skin, heart,
lung, CNS, peripheral_nerve, bile_duct, urothelium, oesophagus, …). Systemic-only entries are
admissible but marked, as hydralazine and procainamide already are.

## C5 — The species is a metabolite

The toxic species must be chemically distinct from the parent and formed by a host or
gut-microbial biotransformation. Parent-is-hazard cases enter only as explicitly labelled
`inverse` / `negative_metabolite` controls, as in the existing set.

Toxicity caused by *impaired* clearance of a metabolite (the perhexiline pattern, inverted)
is admissible and is typed `pgx`.

## C6 — Not already in v0.3, and one fact per source

The parent must not already be a v0.3 row. A toxic species that is *already* in the set under
a different parent **is** admissible, and is in fact valuable: it gives the benchmark two
independent routes to the same species, which separates "the tool cannot write this
structure" from "the tool cannot reach it from this parent". Two such pairs were found
(2-hexanone and n-hexane both → 2,5-hexanedione; and 5-fluorouracil already present via
capecitabine).

Every bibliographic field — author, year, journal, volume, pages, PMID, DOI — is copied from
PubMed metadata retrieved in this run. None is written from recall. This project has twice
recorded a detail produced from memory as fact (the MetabolEx first author; terbinafine's
TBF-A name), and both times the error survived until something deterministic contradicted it.

---

## What the criteria are not

They do not make the set representative. The selection bias recorded in README §6.2 is
unchanged and gets worse, not better, with expansion: these are still the cases the field
solved. They do not settle the organ ontology (README §6.4), and the expansion adds three
new tissue labels (bile_duct, oesophagus, peripheral_nerve) that will need folding in.

And they do not license re-running any tool. Whether the expanded set is re-measured, and
against which arms, is a separate decision; nothing in this folder recomputes a number from
Runs 1–6.
