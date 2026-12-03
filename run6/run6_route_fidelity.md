# Run 6 — route fidelity: which rules actually fire

Traced with `run6_route_trace_proximal.py` (one step at a time from a named
intermediate) and `run6_route_trace_fromparent.py` (all shortest routes from the
parent, depth ≤ 3). Both load the Run 2 rule harness unchanged via `importlib`,
so the 260 GLORYx rules, the explicit-hydrogen handling and the InChIKey matching
are identical to the published Run 2 numbers. The paracetamol → NAPQI tripwire
passes in every run reported here.

This file records *how* a structure was reached, not *whether*. No coverage
number anywhere in the manuscript changes.

---

## 1. Cyclophosphamide → acrolein

The established mechanism: CYP 4-hydroxylation, ring-opening to **aldophosphamide**,
then spontaneous (non-enzymatic) β-elimination releasing acrolein alongside
phosphoramide mustard.
Sources — Ludeman 1999, *Curr Pharm Des* 5(8):627–643, PMID 10469895, explicitly
"an overview of the spontaneous (non-enzymatic) chemistry of the metabolites of
cyclophosphamide, viz. … aldophosphamide … phosphoramide mustard, acrolein";
Dabbish et al. 2024, *J Comput Chem* 45(10):663–670, doi:10.1002/jcc.27280,
"4-hydroxycyclophosphamide equilibrates with the ring-open aldophosphamide that
undergoes β-elimination to yield … phosphoramide mustard and the byproduct acrolein."

What the rule set does:

| | |
|---|---|
| first depth at which acrolein appears | **3** (absent at 1 and 2) |
| bag size at that depth | 3,019 products, exhaustive, frontier cap not reached |
| aldophosphamide in the depth-3 product space? | **No** |

Every route of length ≤ 3 from cyclophosphamide to acrolein:

```
route 1  O=P(O)(NCCCO)N(CCCl)CCCl   <- hydrolysis_(X=X-X_exclude_phosphate)
         O=CCCO                     <- N-dealkylation
         C=CC=O                     <- dehydration_next_to_SP2_b

route 2  O=CCCO[PH](=O)N(CCCl)CCCl  <- N-dealkylation
         O=CCCO                     <- hydrolysis_(X=X-X_exclude_phosphate)
         C=CC=O                     <- dehydration_next_to_SP2_b
```

Both pass through **3-hydroxypropanal** and finish with a dehydration. Neither
passes through aldophosphamide, and the β-elimination is never the step taken.
Starting the enumeration *from* aldophosphamide, acrolein appears at depth 2 by
the same hydrolysis-then-dehydration pair, not by β-elimination.

So the rule set can write the product and cannot write the pathway. The
dehydration of 3-hydroxypropanal to acrolein is sound chemistry in general; it is
not this drug's bioactivation route.

## 2. Felbamate → atropaldehyde

The established mechanism: ester hydrolysis to the monocarbamate, oxidation to
**3-carbamoyl-2-phenylpropionaldehyde**, then spontaneous elimination of carbamate.
Source — Thompson, Kinter & Macdonald 1996, *Chem Res Toxicol* 9(8):1225–1229,
doi:10.1021/tx9601566: that aldehyde is "highly unstable at physiological pH
(t½ ≤ 30 s)" and undergoes "facile elimination to 2-phenylpropenal"; Thompson et al.
1999, *Epilepsia* 40(6):769–776, doi:10.1111/j.1528-1157.1999.tb00777.x calls it
"spontaneous elimination". (Both are CRT/Epilepsia primaries; the first is in CRT.)

| | |
|---|---|
| first depth at which atropaldehyde appears | **3** (absent at 1 and 2) |
| bag size at that depth | 1,701 products, exhaustive |

All three shortest routes end in `dehydration_next_to_SP2_b` acting on a hydroxy
species; the documented elimination from the aldehyde carbamate is never taken.
The real proximal metabolite *is* reachable (`oxidative ether cleavage`, one step),
but the enumerator does not then eliminate from it — it dehydrates a different
intermediate.

## 3. Methoxyflurane → dichloroacetic acid — not expressible

Enzymatic step established as O-demethylation, which co-releases fluoride and DCAA
(Kharasch et al. 2006, *Anesthesiology* 105(4):737–745,
doi:10.1097/00000542-200610000-00020: "nephrotoxicity seems to result from
O-demethylation, which forms both fluoride and DCAA").

Started from the O-demethylated species itself (2,2-difluoro-1,1-dichloroethanol),
all 260 rules, depth 2: 53 products, **DCAA absent**. Run 2 had already excluded it
from the parent exhaustively to depth 5 (29,972 products). The loss of both
fluorines is not in the vocabulary at any depth.

## 4. Leflunomide → teriflunomide — not expressible

**My first classification of this was wrong and is corrected here.** I had it as a
purely non-enzymatic ring opening. Kalgutkar et al. 2003, *Drug Metab Dispos*
31(10):1240–1250, doi:10.1124/dmd.31.10.1240 shows the isoxazole N–O scission is
**CYP1A2-catalysed** — NADPH-dependent, furafylline-sensitive, attributed to the
p450Fe(II) form — while also proceeding non-enzymatically in plasma and with human
serum albumin. It is therefore an enzymatic reaction whose *type* is missing from
the rule set, not a non-enzymatic step. Reclassified T6, not T4.

Depth 2 from the parent: 124 products, absent. Run 2: absent to depth 5
(60,003 products, cap reached, so a lower bound). Notably the rule set does contain
`dehydration of an aldoxime to a nitrile`, which is Kalgutkar's own mechanistic
analogy for this scission — the analogy is encoded, the reaction is not.

## 5. Benzene → benzene oxide — not expressible (T5 control)

One step from benzene: 2 products, oxide absent. Depth 2: 10 products, absent.
Run 2: absent to depth 5 (6,937 products). The `epoxidation` rule is present but
requires an aliphatic C=C, so an aromatic ring is out of its scope; the aromatic
rules encode the net C–H → C–OH transformation and step over the oxide. Phenol,
hydroquinone and 1,4-benzoquinone are all reached by depth 2, so this is not a
coverage failure on benzene's metabolism — only on its electrophile.

---

## What this adds beyond Run 2

Run 2 established *that* five species are missed at matched depth and that three
are missed at any depth. Run 6 adds *why*, and separates two failure modes that a
coverage number conflates:

* **cost-limited, mechanism-infidelic** (acrolein, atropaldehyde): the structure is
  expressible but only at depth 3, a ~10× larger candidate set, and only by a route
  that is not the documented bioactivation pathway.
* **inexpressible** (dichloroacetic acid, teriflunomide, benzene oxide): no depth
  suffices, for a reason that can be named per species.
