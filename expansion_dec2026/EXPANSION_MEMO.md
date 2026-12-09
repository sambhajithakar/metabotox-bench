# Expanding the mechanism gold set beyond n = 18 — what was found

3 December 2026. Files in this folder. No tool was re-run, no number from Runs 1–6 was
recomputed, and the manuscript was not touched.

---

## The number, first

**17 new drug/chemical → mechanism-established toxic-metabolite pairs passed the criteria.**
Six candidates were examined and not admitted, each with the citation that excludes it.

| | count |
|---|---|
| Existing v0.3 rows | 46 |
| Existing evaluable transformations (structures, both sides) | 18 |
| **New pairs passing C1–C6** | **17** |
| &nbsp;&nbsp;of which both structures retrieved (so evaluable) | **14** |
| &nbsp;&nbsp;flagged `structure_unavailable` | 3 |
| Rejected outright, on a cited human-negative finding | 2 |
| Annexed (mechanism established in rodents only) | 3 |
| Pending (species accepted, citation not secured in this run) | 1 |

So the gold set goes to **63 rows**, and the count that actually caps what any generator can
be measured against goes **from 18 to 32** — a **1.8×** increase. Two of the 32 should then
be set aside from the measured denominator for reasons given below, leaving **30
measurable**, against 18 now. That is the honest answer to "how much bigger": it is not the
2–3× that dropping the human-evidence rule would have bought.

The three flagged `structure_unavailable` fail for one reason, and it is the same reason the
existing set has 24 such rows: the *reactive species itself* has no public structure record.
They are NCQ-344 (remoxipride's hydroquinone — MeSH carries it as a supplementary record
with registry numbers only), teucrin A's furan epoxide, and DHP, the pyrrolic ester from
pyrrolizidine alkaloids. For DHP a page purporting to give the structure was found and
**rejected**: it draws a methoxy-pyrrolizinol rather than a 1-hydroxymethyl-7-hydroxy
compound, and lists two different compounds under the same name. A row with no structure is
still a gold-set row; it is simply out of the measured denominator, as methanol already is.

Two of the 14 structured rows are **valid gold-set rows that must also be excluded from the
measured denominator**, and saying so up front is cheaper than being caught at review:
dichloromethane → carbon monoxide, and inorganic arsenic → MMA(III). Reasons under
"Entries worth arguing about" below.

## What makes this an honest expansion rather than a bigger one

The criteria were written first and are in `INCLUSION_CRITERIA.md`. The rule that does the
work is **C2: the organ injury must be documented in humans.** The existing 18 all satisfy
it — every one is a human drug or a human poisoning — but the README never said so, and the
rodent bioactivation literature is far larger and far better characterised than the human
one. Had C2 been left out, this expansion could have reported 35 or 40 new species by
reaching for bromobenzene, thioacetamide, 4-ipomeanol, carbon tetrachloride and the rest of
the canon, and the benchmark would silently have stopped measuring what the paper says it
measures.

C2 earns its keep twice, in opposite directions:

- **2-butoxyethanol → butoxyacetic acid** fails on its own cited evidence. Udden
  (*J Appl Toxicol* 2000;20(5):381-7, PMID 11139168) reports that human erythrocytes
  incubated with up to 2.0 mM BAA "exhibited none of the morphological changes observed in
  rat erythrocytes". The rat haemolysis is real; the human cell is not susceptible.
- **Styrene → styrene-7,8-oxide** fails on the organ. Rueff et al. (*Clin Chim Acta*
  2009;399(1-2):8-23, PMID 18845133) call styrene oxide "directly responsible for the
  genotoxic effects of styrene" and note IARC group 2A for it — and in the same review,
  that "epidemiologic evidence does not suggest a causal association between styrene and
  any forms of cancer in humans". A famous epoxide with no human organ to attribute.

Both are recorded in `gold_set_candidates_v0.4.csv` with verdict `REJECT_*`, so the next
person does not re-derive them.

## Two errors this run caught in my own work

Both are written up because the project's rule is that curation errors are recorded, not
quietly fixed — and because two in one sitting, of the same shape, is worth noticing. The
shape is a detail that is almost right and entirely plausible.

### Menthofuran: a wrong name that OPSIN parsed faithfully

Full write-up in `MENTHOFURAN_NAME_ERROR.md`. I supplied the IUPAC name
*(7aR)-4,7a-dimethyl-5,6,7,7a-tetrahydro-1-benzofuran* from recall; OPSIN converted it
faithfully; the ChEBI record for menthofuran disagrees in the **first InChIKey block**
(`BJDCVWBYHKUUHB` against `YGWKXXYGDYYFJU`), so the two names describe different
constitutions and mine was wrong.

This is the terbinafine catch running backwards and it has a protocol consequence. In v0.3,
the gold set held a wrong *name* and OPSIN rendered it into a visibly wrong structure. Here
OPSIN was faithful to a wrong name and only the second, independent route exposed it. The
protocol as written treats Route A and Route B as alternatives; that holds for a name drawn
from a curated set, which has its own provenance, but **not** for a name the curator
supplies, which is every new row here. `build_candidates.py` now *asserts* first-block
agreement for every Route A row, so a disagreement of this kind fails the build.

### Diethylene glycol: the wrong metabolite

I came in holding that diethylene glycol's nephrotoxic metabolite is **2-HEAA**. Landry,
Martin & McMartin (*Toxicol Sci* 2011;124(1):35-44, PMID 21856646) test both candidates
head to head in human proximal tubule cells: DEG and 2-HEAA produced **no cell death**;
**diglycolic acid** produced dose-dependent necrosis above 25 mmol/l with ATP depletion,
and a dicarboxylate-transporter inhibitor protected against it.

The entry is therefore diglycolic acid, and 2-HEAA has been written into
`negative_species_distractors.csv` as an explicit wrong answer — a species a model or a
generator could plausibly name and that the primary literature specifically rules out.
The gold set has had no such file, and it should: a benchmark that only lists right answers
cannot distinguish a tool that is right from a tool that is vague.

With menthofuran above, that makes four such errors in this project's history (MetabolEx's
first author; terbinafine's TBF-A name; and these two), every one caught by a deterministic
external check rather than by re-reading. The practical lesson for the rest of the
manuscript work is narrow and worth stating: **a detail I can produce fluently is not
thereby verified**, and the cheap fix is a second independent source rather than more care.

## The five entries worth the paper's attention

Most of the 17 simply enlarge *n*. These five change what the set can show.

**1. Remoxipride → NCQ-344 hydroquinone → para-quinone (bone marrow, aplastic anaemia).**
Erve et al. (*Chem Res Toxicol* 2004;17(4):564-71, PMID 15089099) detect the GSH conjugates
and show stimulated human neutrophils oxidise NCQ-344 to the para-quinone; McGuinness et al.
(*Chem Biol Interact* 1999;121(3):253-65, PMID 10462057) show the catechol and hydroquinone
metabolites induce apoptosis in human bone marrow progenitors while three phenol metabolites
do not — and note that benzene does the same thing. Remoxipride was withdrawn in December
1993 after human aplastic anaemia.

This is the sharpest addition for *this* paper, because **benzene is the set's hardest
row** — the one no rule set reaches at any depth. Remoxipride is a second, independent
parent converging on benzene's own toxic species class, mechanism and target organ. It turns
a single awkward data point into a pair, and it separates two things one parent conflates:
whether a tool can *write* a hydroquinone/quinone, and whether it can *reach* one from a
given scaffold.

**2. Flucloxacillin → 5'-hydroxymethylflucloxacillin (bile duct, cholestatic injury).**
Lakehal et al. (*Chem Res Toxicol* 2001;14(6):694-701, PMID 11409940) is the paper's central
claim demonstrated in a single experiment, in human cells: flucloxacillin is not cytotoxic
to human hepatocytes (n = 12) or human biliary epithelial cells (n = 19); conditioned medium
from flucloxacillin-exposed hepatocytes kills BEC; so does medium from human liver microsomes
or recombinant human CYP3A4; the major metabolite is identified; CYP3A4 inhibition stops its
formation; and the **purified metabolite is toxic to BEC and not to hepatocytes**. Parent
harmless, metabolite formed in one cell type, injury in another.

The species is a plain benzylic hydroxylation, well inside any rule vocabulary, which makes
it a clean reachability test rather than a foregone miss — and it gives the set its first
`bile_duct` row.

**3. Ethanol → acetaldehyde (oesophagus, ALDH2).** Matejcic, Gunter & Ferrari
(*Carcinogenesis* 2017;38(9):859-872, PMID 28645180) review the human evidence that ADH1B,
ADH1C and ALDH2 polymorphisms set OSCC risk through acetaldehyde metabolism.

This is the **mirror of perhexiline**, which the set already has. Perhexiline: failure to
metabolise the *parent* causes toxicity. Ethanol: failure to clear the *metabolite* does. A
model that has learned "metabolism detoxifies" gets both wrong in opposite directions, which
is the single most useful property a control row can have. It also partly answers README
§3b, which records that only one clean inverse control survived curation and calls expanding
that class "the highest-value addition to v0.3".

**4. n-Hexane and 2-hexanone, both → 2,5-hexanedione (peripheral nerve).** Couri & Milks
(*Annu Rev Pharmacol Toxicol* 1982;22:145-66, PMID 7044283) covers both parents. Admitted
deliberately as a **two-parent/one-species pair** — the set has never had one for a
metabolite-driven row. 2-Hexanone reaches the species by the shorter route, so a tool that
hits one and misses the other is making a statement about path length, not vocabulary.

**5. Pulegone (pennyroyal) → menthofuran (liver).** Anderson et al. (*Ann Intern Med*
1996;124(8):726-34, PMID 8633832) quantify menthofuran in the serum of poisoned patients
(including a fatal case) and detect protein-bound adducts of pennyroyal metabolites in human
liver. Evidence does not get much more direct than measuring the metabolite in the people it
injured.

## Entries worth arguing about

**Dichloromethane → carbon monoxide** is the hardest row in the expansion and is included
for that reason. Sweeney et al. (*Toxicol Lett* 2004;154(3):201-16, PMID 15501612) fit the
oxidative rate in 13 human volunteers from exhaled CO and blood carboxyhaemoglobin. The
toxic species is a diatomic gas acting as a haem ligand: **no reaction rule in any of the
four arms can emit it, and no enumerator represents it as a product.** It is methanol →
formic acid taken to the limit, and it belongs in Run 6's outside-vocabulary group. Its
confidence is `medium` because the citation establishes the human metabolic route, not the
injury; the clinical CO-poisoning citation still needs attaching.

**Inorganic arsenic → MMA(III)** is a legitimate mechanism row with a definable structure
(Ge et al., *Toxicology* 2013;312:30-5, PMID 23891734 — human urothelial cells, malignant
transformation) whose bioactivating step is arsenic methylation. No organic rule set
represents that at all. Like methanol in the deployed-GLORYx arm, it must be **excluded
from the denominator rather than scored as a miss**.

**Tramadol** shares its mechanism and its single citation with codeine, so it is
near-duplicate evidence rather than independent. My inclination is to keep codeine and drop
tramadol; it is in the table at `medium` so the choice is visible.

**Aflatoxin B1 → exo-8,9-epoxide is marked PENDING, not passed.** It will almost certainly
pass. The two papers this run retrieved do not carry the claim — one is a DNA-glycosylase
variant study, the other characterises *pig* CYP3A29. This is the single entry where typing
a confident citation from memory would have been easiest and least detectable, which is why
it is pending rather than written in. Same status for phenacetin → p-phenetidine (PMID
467070 has no abstract indexed), and for tacrine → quinone methide and methimazole, for
which PubMed returns no record pairing those terms at all.

One negative result worth recording: **cisapride → norcisapride is not supported.** README
§3b proposes it as a candidate for the missing inverse-control class. PubMed has no record
pairing norcisapride with hERG. The README's own rule — "do not add any of them without a
primary reference" — rules it out.

## What this does and does not do for the paper

It removes the weakness the manuscript currently concedes. It does **not** make the set
representative; the selection bias in README §6.2 gets worse, because these are still the
cases the field solved, and now with an explicit human-evidence filter on top. Both should be
said in the same sentence.

Three new tissue labels — `bile_duct`, `oesophagus`, `peripheral_nerve` — need folding into
the organ ontology (README §6.4) before any label schema is frozen.

And the expansion creates work rather than finishing it: **re-measuring means redoing
Runs 1–5 at larger n, so every coverage number in the paper changes.** That is not an
addendum, and whether it is worth doing now — against a manuscript that is built, cover
letter and all, at n = 18 — is the coordinator's call, not this thread's. An honest
alternative is to deposit v0.4 as the resource, report it in the paper as the expansion the
next evaluation will use, and leave the measured numbers where they are.

## Reproducing this

`build_candidates.py` regenerates `gold_set_candidates_v0.4.csv` from names and citations.
It does not store structures as literals: Route B structures are re-derived by running OPSIN
over the curated IUPAC name and recomputing the InChIKey with RDKit on every build, and
Route A structures are read from `route_a_records.tsv` with the page's InChIKey **asserted**
against the recomputed one, so a transcription error in either field fails the build rather
than entering the file. Hand-edit the CSV and that guarantee is gone; edit the script.
