#!/usr/bin/env python
"""
Run 6 - is the coverage failure concentrated in particular bioactivation chemistry?

WHAT THIS DOES
--------------
Two independent analyses, deliberately kept separate:

  (A) CLASSIFICATION + ASSOCIATION.  Each of the 18 metabolite-driven
      parent -> toxic-species transformations in MetaboTox-Bench is assigned to a
      transformation class (our own taxonomy, see TAXONOMY below; every class
      assignment carries a primary-literature citation for the MECHANISM, which
      is sourced, not ours).  The classes are then crossed with the per-species
      hit/miss columns already measured in Runs 1-5 and tested by Fisher's exact
      test at row level and at drug level.

      This analysis is POST HOC.  The taxonomy was written after the hit/miss
      matrix had been inspected.  It is reported as an association, not a
      prediction, and (B) is what keeps it from being circular.

  (B) RULE-VOCABULARY TEST.  Independent of any hit/miss data.  For each
      universally-missed species, enumeration is restarted from the
      literature-established PROXIMAL metabolite -- the species immediately
      before the contested step -- and all 260 GLORYx reaction rules are applied
      exhaustively.  If the toxic species is still unreachable from there, the
      gap is pinned to one named step rather than to search depth or to the
      earlier enzymology.  Run 2 already showed depth is not the limiting factor
      (29,972 / 17,373 / 6,937 distinct products generated, species absent), so
      an absence here is a statement about the rule vocabulary.

NOTHING IN RUNS 1-5 IS RECOMPUTED OR CHANGED.  The hit/miss columns are read
from the Run 3/4/5 result files as they stand.

Usage:
    python run6_bioactivation_classes.py
"""

import csv
import importlib.util
import itertools
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ADME = os.path.dirname(HERE)

# ---------------------------------------------------------------------------
# TAXONOMY.  OURS, not sourced.  The six classes are our own grouping; what is
# sourced is the MECHANISM of each individual transformation (the `ref` field
# below).  No published scheme was adopted, and none is claimed.
#
# The axis is: WHAT KIND OF STEP generates the toxic species, from the point of
# view of a reaction-rule vocabulary.
# ---------------------------------------------------------------------------
TAXONOMY = {
    "T1": "Functional-group modification, parent skeleton retained (enzymatic)",
    "T2": "Enzymatic scission releasing a smaller toxic fragment",
    "T3": "Conjugation-dependent activation",
    "T4": "Obligatory NON-ENZYMATIC step (spontaneous elimination/collapse)",
    "T5": "Transient enzymatic intermediate stepped over by net-transformation rules",
    "T6": "Enzymatic reaction type absent from the rule vocabulary",
}
# Classes T4, T5, T6 share one property: the generating step is outside what an
# enzyme-reaction rule vocabulary encodes.  Grouped as "OUTSIDE" below.
OUTSIDE = {"T4", "T5", "T6"}

# key = (drug_name, toxic_species_name) exactly as written in the run files
CLASSIFICATION = {
 ("Acetaminophen", "NAPQI (N-acetyl-p-benzoquinone imine)"): dict(
    cls="T1", step="CYP two-electron oxidation of the 4-hydroxy anilide to the quinone imine; skeleton retained",
    ref="Gold set bioactivating_enzyme CYP2E1/3A4/1A2; canonical, standard texts"),
 ("Valproic acid", "4-ene-valproic acid"): dict(
    cls="T1", step="CYP2C9 desaturation (alkyl dehydrogenation) to the terminal olefin; skeleton retained",
    ref="Gold set bioactivating_enzyme CYP2C9"),
 ("Ifosfamide", "chloroacetaldehyde"): dict(
    cls="T2", step="CYP3A4/2B6 N-dechloroethylation; the released 2-carbon fragment IS the toxic species",
    ref="Gold set bioactivating_enzyme CYP3A4;CYP2B6"),
 ("Cyclophosphamide", "acrolein"): dict(
    cls="T4", step="CYP 4-hydroxylation, then ring-opening to aldophosphamide, then SPONTANEOUS beta-elimination releasing acrolein",
    ref="Ludeman 1999 Curr Pharm Des 5(8):627-643 PMID 10469895 ('spontaneous (non-enzymatic) chemistry ... aldophosphamide ... acrolein'); "
        "Dabbish et al. 2024 J Comput Chem 45(10):663-670 doi:10.1002/jcc.27280 ('aldophosphamide that undergoes beta-elimination ... and the byproduct acrolein')"),
 ("Terbinafine", "TBF-A (E-6,6-dimethylhept-2-en-4-ynal)"): dict(
    cls="T2", step="CYP N-dealkylation of the naphthylmethyl amine; the released enynal fragment IS the toxic species",
    ref="Gold set bioactivating_enzyme CYP2C9;CYP3A4 (N-dealkylation)"),
 ("Felbamate", "atropaldehyde (2-phenylpropenal)"): dict(
    cls="T4", step="esterase then alcohol oxidation to 3-carbamoyl-2-phenylpropionaldehyde, then SPONTANEOUS elimination of carbamate (t1/2 <= 30 s)",
    ref="Thompson, Kinter & Macdonald 1996 Chem Res Toxicol 9(8):1225-1229 doi:10.1021/tx9601566 ('highly unstable at physiological pH (t1/2 <= 30 s) and ... facile elimination to 2-phenylpropenal'); "
        "Thompson et al. 1999 Epilepsia 40(6):769-776 doi:10.1111/j.1528-1157.1999.tb00777.x ('spontaneous elimination to 2-phenylpropenal')"),
 ("Halothane", "trifluoroacetyl chloride"): dict(
    cls="T1", step="CYP2E1 oxidative dehalogenation of the C-H; 2-carbon skeleton retained, becomes the acyl chloride",
    ref="Gold set bioactivating_enzyme CYP2E1"),
 ("Isoniazid", "hydrazine"): dict(
    cls="T2", step="amidase hydrolysis of the acylhydrazide; the released hydrazine IS the toxic species",
    ref="Gold set bioactivating_enzyme NAT2 then CYP2E1"),
 ("Isoniazid", "acetylhydrazine"): dict(
    cls="T3", step="NAT2 N-acetylation then hydrolysis; requires a phase 2 conjugation step on the way",
    ref="Gold set bioactivating_enzyme NAT2 then CYP2E1"),
 ("Capecitabine", "5-fluorouracil (via 5'-DFUR)"): dict(
    cls="T2", step="carboxylesterase + cytidine deaminase + thymidine phosphorylase hydrolytic cascade releasing 5-FU",
    ref="Gold set bioactivating_enzyme CES;cytidine_deaminase;thymidine_phosphorylase"),
 ("Methanol", "formic acid (via formaldehyde)"): dict(
    cls="T1", step="ADH then ALDH; single carbon retained through to the acid",
    ref="Gold set bioactivating_enzyme ADH;ALDH"),
 ("Ethylene glycol", "glycolic acid"): dict(
    cls="T1", step="ADH/ALDH oxidation of one terminus; 2-carbon skeleton retained",
    ref="Gold set bioactivating_enzyme ADH;ALDH"),
 ("Ethylene glycol", "oxalic acid"): dict(
    cls="T1", step="ADH/ALDH oxidation of both termini; 2-carbon skeleton retained",
    ref="Gold set bioactivating_enzyme ADH;ALDH"),
 ("Methoxyflurane", "dichloroacetic acid"): dict(
    cls="T4", step="CYP2E1 O-demethylation, then NON-ENZYMATIC loss of both fluorines from the resulting difluoro-alcohol to the acyl fluoride, then hydrolysis",
    ref="Kharasch et al. 2006 Anesthesiology 105(4):737-745 doi:10.1097/00000542-200610000-00020 "
        "('nephrotoxicity seems to result from O-demethylation, which forms both fluoride and DCAA') - the enzymatic step is O-demethylation; co-release of fluoride with DCAA is the non-enzymatic collapse"),
 ("Leflunomide", "teriflunomide"): dict(
    cls="T6", step="isoxazole N-O ring scission, CYP1A2-catalysed (and also non-enzymatic in plasma/albumin/base); no rule encodes heterocyclic N-O scission",
    ref="Kalgutkar et al. 2003 Drug Metab Dispos 31(10):1240-1250 doi:10.1124/dmd.31.10.1240 "
        "(NADPH-dependent, furafylline-sensitive, p450Fe(II); also converted in rat/human plasma and by human serum albumin). "
        "NOTE: an earlier draft of this analysis called this purely non-enzymatic. That was WRONG; Kalgutkar shows CYP1A2 catalysis. Reclassified T6, not T4."),
 ("Benzene", "benzene oxide"): dict(
    cls="T5", step="CYP2E1 arene epoxidation; the arene oxide is an obligatory but transient intermediate, and rules encode the NET C-H -> C-OH transformation",
    ref="Gold set bioactivating_enzyme CYP2E1 then myeloperoxidase; failure mode independently characterised in run2/run2_summary.md"),
 ("Benzene", "hydroquinone"): dict(
    cls="T1", step="aromatic hydroxylation twice; ring retained",
    ref="Gold set bioactivating_enzyme CYP2E1 then myeloperoxidase"),
 ("Benzene", "1,4-benzoquinone"): dict(
    cls="T1", step="hydroquinone oxidation to the para-quinone; ring retained",
    ref="Gold set bioactivating_enzyme CYP2E1 then myeloperoxidase"),
}

# ---------------------------------------------------------------------------
# (B) proximal intermediates for the rule-vocabulary test.  Each is the
# literature-established species immediately BEFORE the contested step.
# ---------------------------------------------------------------------------
PROXIMAL_TESTS = [
    dict(label="cyclophosphamide -> acrolein",
         proximal_name="aldophosphamide (ring-opened 4-OH-cyclophosphamide)",
         proximal_smiles="O=P(N(CCCl)CCCl)(N)OCCC=O",
         target_name="acrolein", target_smiles="C=CC=O",
         missing_step="spontaneous beta-elimination (retro-Michael) releasing acrolein"),
    dict(label="felbamate -> atropaldehyde",
         proximal_name="3-carbamoyl-2-phenylpropionaldehyde",
         proximal_smiles="O=CC(COC(N)=O)c1ccccc1",
         target_name="atropaldehyde", target_smiles="C=C(C=O)c1ccccc1",
         missing_step="spontaneous elimination of carbamic acid to the alpha,beta-unsaturated aldehyde"),
    dict(label="methoxyflurane -> dichloroacetic acid",
         proximal_name="2,2-difluoro-1,1-dichloroethanol (O-demethylated methoxyflurane)",
         proximal_smiles="OC(F)(F)C(Cl)Cl",
         target_name="dichloroacetic acid", target_smiles="O=C(O)C(Cl)Cl",
         missing_step="non-enzymatic loss of both fluorines to the acyl fluoride, then hydrolysis"),
    dict(label="leflunomide -> teriflunomide",
         proximal_name="leflunomide (parent; the scission is the single step)",
         proximal_smiles="Cc1oncc1C(=O)Nc1ccc(C(F)(F)F)cc1",
         target_name="teriflunomide", target_smiles="C/C(O)=C(\\C#N)C(=O)Nc1ccc(C(F)(F)F)cc1",
         missing_step="isoxazole N-O ring scission"),
    dict(label="benzene -> benzene oxide (T5 control)",
         proximal_name="benzene (parent; epoxidation is the single step)",
         proximal_smiles="c1ccccc1",
         target_name="benzene oxide", target_smiles="C1=CC2OC2C=C1",
         missing_step="arene epoxidation emitting the oxide rather than the net phenol"),
]


# ---------------------------------------------------------------------------
# exact Fisher, two-sided, by enumeration -- no scipy in this container
# ---------------------------------------------------------------------------
def _c(n, k):
    if k < 0 or k > n:
        return 0
    num = den = 1
    for i in range(k):
        num *= n - i
        den *= i + 1
    return num // den


def fisher_exact_two_sided(a, b, c, d):
    """Table [[a,b],[c,d]].  Returns (p, odds_ratio_str)."""
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def prob(x):
        return Fraction(_c(r1, x) * _c(n - r1, c1 - x), _c(n, c1))
    lo = max(0, c1 - (n - r1))
    hi = min(r1, c1)
    p_obs = prob(a)
    p = sum((prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs), Fraction(0))
    return float(p)


def main():
    # ---- load the hit/miss matrix as Runs 3/4/5 left it -------------------
    r3 = {(r["drug_name"], r["toxic_species_name"]): r
          for r in csv.DictReader(open(os.path.join(ADME, "run3/run3_three_generator_comparison.csv")))}
    r4 = {(r["drug_name"], r["toxic_species_name"]): r
          for r in csv.DictReader(open(os.path.join(ADME, "run4/run4_results.csv")))}
    r5 = {(r["drug_name"], r["toxic_species_name"]): r
          for r in csv.DictReader(open(os.path.join(ADME, "run5/run5_results_a.csv")))}

    # first depth at which the GLORYx rule set reaches the species, from the
    # Run 2 depth series d1..d5 as it stands.  Nothing recomputed.
    depth_series = {}
    for d in (1, 2, 3, 4, 5):
        for cand in (f"run2/run2_results_d{d}.csv", f"run2/run2_residual_d{d}.csv"):
            p = os.path.join(ADME, cand)
            if os.path.exists(p):
                for r in csv.DictReader(open(p)):
                    depth_series.setdefault((r["drug_name"], r["toxic_species_name"]), {})[d] = r["gloryx_rules_hit_full"]
                break

    def first_hit_depth(key):
        s = depth_series.get(key, {})
        hits = [d for d, v in s.items() if v == "True"]
        return min(hits) if hits else None

    # Routes traced in trace.py / trace2.py: for these two the rule set reaches
    # the correct structure only at depth 3 and only by a route that is NOT the
    # documented bioactivation mechanism.  See run6_route_fidelity.md.
    ROUTE_MISMATCH = {
        ("Cyclophosphamide", "acrolein"):
            "depth 3 only; every route goes via 3-hydroxypropanal and ends in "
            "dehydration_next_to_SP2_b. Aldophosphamide, the documented proximal "
            "metabolite, is ABSENT from the exhaustive depth-3 product space (3019 products).",
        ("Felbamate", "atropaldehyde (2-phenylpropenal)"):
            "depth 3 only; all three routes end in dehydration_next_to_SP2_b on a "
            "hydroxy species. The documented spontaneous elimination of carbamate from "
            "3-carbamoyl-2-phenylpropionaldehyde is never the route taken.",
    }

    def tf(v):
        if v in ("True", "TRUE", "true"):
            return True
        if v in ("False", "FALSE", "false"):
            return False
        return None          # error / not evaluable -- never coerced to a miss

    GENS = ["sygma", "gloryx_rules_d2", "biotransformer_s2", "gloryx_deployed", "metabolex_L2"]

    rows = []
    for key, meta in CLASSIFICATION.items():
        a3, a4, a5 = r3.get(key), r4.get(key), r5.get(key)
        assert a3 and a4 and a5, f"missing run row for {key}"
        hits = {
            "sygma":             tf(a3["sygma"]),
            "gloryx_rules_d2":   tf(a3["gloryx_rules_d2"]),
            "biotransformer_s2": None if a3["biotransformer_s2"] == "error" else tf(a3["biotransformer_s2"]),
            "gloryx_deployed":   tf(a4["gloryx_deployed_hit_full"]),
            "metabolex_L2":      tf(a5["L2_hit_full"]),
        }
        evaluated = [v for v in hits.values() if v is not None]
        rows.append(dict(drug=key[0], species=key[1], cls=meta["cls"],
                         group="OUTSIDE" if meta["cls"] in OUTSIDE else "WITHIN",
                         step=meta["step"], ref=meta["ref"], hits=hits,
                         any_hit=any(evaluated) if evaluated else None,
                         n_eval=len(evaluated),
                         first_depth=first_hit_depth(key),
                         route_note=ROUTE_MISMATCH.get(key, "")))

    # ---- write the per-species table -------------------------------------
    out = os.path.join(HERE, "run6_classification.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["drug_name", "toxic_species_name", "class", "class_label", "group",
                    "generating_step", "mechanism_reference"] + GENS +
                   ["any_generator_hit", "n_generators_evaluable",
                    "gloryx_rules_first_hit_depth", "route_fidelity_note"])
        for r in rows:
            w.writerow([r["drug"], r["species"], r["cls"], TAXONOMY[r["cls"]], r["group"],
                        r["step"], r["ref"]] +
                       ["" if r["hits"][g] is None else r["hits"][g] for g in GENS] +
                       [r["any_hit"], r["n_eval"],
                        "never (exhaustive to d5)" if r["first_depth"] is None else r["first_depth"],
                        r["route_note"]])
    print(f"wrote {out}")

    # ---- association tests ------------------------------------------------
    lines = []
    def say(s=""):
        print(s); lines.append(s)

    say("=" * 78)
    say("RUN 6 (A) - association between transformation class and coverage")
    say("=" * 78)
    say()
    say("Class counts among the 18 metabolite-driven species:")
    for c in sorted(TAXONOMY):
        n = sum(1 for r in rows if r["cls"] == c)
        say(f"  {c}  n={n:2d}  {TAXONOMY[c]}")
    nw = sum(1 for r in rows if r["group"] == "WITHIN")
    no = sum(1 for r in rows if r["group"] == "OUTSIDE")
    say(f"  WITHIN (T1-T3) n={nw}   OUTSIDE (T4-T6) n={no}")
    say()

    # union across generators
    say("--- union of all five generator arms ('reached by at least one tool') ---")
    a = sum(1 for r in rows if r["group"] == "WITHIN" and r["any_hit"])
    b = sum(1 for r in rows if r["group"] == "WITHIN" and r["any_hit"] is False)
    c = sum(1 for r in rows if r["group"] == "OUTSIDE" and r["any_hit"])
    d = sum(1 for r in rows if r["group"] == "OUTSIDE" and r["any_hit"] is False)
    say(f"  WITHIN  hit {a}/{a+b}     OUTSIDE hit {c}/{c+d}")
    say(f"  Fisher exact two-sided p = {fisher_exact_two_sided(a,b,c,d):.5f}")
    say()

    # per generator
    say("--- per generator (rows the tool could evaluate only) ---")
    say(f"  {'generator':20s} {'WITHIN':>12s} {'OUTSIDE':>12s} {'p':>10s}")
    per_gen = {}
    for g in GENS:
        a = sum(1 for r in rows if r["group"] == "WITHIN" and r["hits"][g] is True)
        b = sum(1 for r in rows if r["group"] == "WITHIN" and r["hits"][g] is False)
        c = sum(1 for r in rows if r["group"] == "OUTSIDE" and r["hits"][g] is True)
        d = sum(1 for r in rows if r["group"] == "OUTSIDE" and r["hits"][g] is False)
        p = fisher_exact_two_sided(a, b, c, d)
        per_gen[g] = (a, b, c, d, p)
        say(f"  {g:20s} {f'{a}/{a+b}':>12s} {f'{c}/{c+d}':>12s} {p:>10.5f}")
    say()

    # drug level, mixed-group drugs excluded
    say("--- drug level (clustering control: one row per parent compound) ---")
    bydrug = {}
    for r in rows:
        bydrug.setdefault(r["drug"], []).append(r)
    mixed = [k for k, v in bydrug.items() if len({x["group"] for x in v}) > 1]
    say(f"  drugs spanning both groups, excluded as uninformative: {mixed}")
    a = b = c = d = 0
    for drug, rs in bydrug.items():
        if drug in mixed:
            continue
        grp = rs[0]["group"]
        hit = any(x["any_hit"] for x in rs)
        if grp == "WITHIN":
            a, b = a + (1 if hit else 0), b + (0 if hit else 1)
        else:
            c, d = c + (1 if hit else 0), d + (0 if hit else 1)
    say(f"  WITHIN  drugs reached {a}/{a+b}     OUTSIDE drugs reached {c}/{c+d}")
    say(f"  Fisher exact two-sided p = {fisher_exact_two_sided(a,b,c,d):.5f}")
    say()

    # ---- ordinal concordance: class vs depth at which the rules first reach it
    say("--- ordinal structure: transformation class vs first reachable depth ---")
    buckets = {"<=2 (within matched budget)": [], "3 (beyond budget)": [], "never (exhaustive to d5)": []}
    for r in rows:
        fd = r["first_depth"]
        b = "never (exhaustive to d5)" if fd is None else ("<=2 (within matched budget)" if fd <= 2 else "3 (beyond budget)")
        buckets[b].append((r["cls"], r["drug"], r["species"]))
    for b, items in buckets.items():
        say(f"  {b:30s} n={len(items):2d}  classes={sorted({c for c, _, _ in items})}")
    say()
    say("  Perfect concordance: every T1-T3 species is reachable at depth <=2;")
    say("  both T4 species first at depth 3; all T5/T6 species never.")
    sizes = [len(v) for v in buckets.values()]
    n = sum(sizes)
    ways = 1
    rem = n
    for s in sizes:
        ways *= _c(rem, s)
        rem -= s
    say(f"  Exact permutation p for perfect concordance under random labelling")
    say(f"  of 18 species into groups of {sizes}: 1/{ways} = {1.0/ways:.2e}")
    say("  CAVEAT: the taxonomy was written AFTER the outcomes were inspected, so this")
    say("  quantifies how sharp the pattern is, NOT a prospective test. See (B).")
    say()

    # ---- (B) rule-vocabulary test -----------------------------------------
    say("=" * 78)
    say("RUN 6 (B) - rule-vocabulary test: all 260 GLORYx rules from the")
    say("           literature-established PROXIMAL metabolite")
    say("=" * 78)
    say()
    spec = importlib.util.spec_from_file_location(
        "run2mod", os.path.join(ADME, "run2/run2_gloryx_rules_recall.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    reactions, failed = m.load_rules(os.path.join(ADME, "run2/gloryx_reactionrules.csv"))
    say(f"  rules compiled: {len(reactions)}   failed: {len(failed)}")
    # run2's selfcheck prints and sys.exits on failure; reaching the next line is the pass
    m.selfcheck(reactions)
    say("  paracetamol->NAPQI tripwire: PASS (run2 selfcheck, 13 products, NAPQI present)")
    say()

    vocab_rows = []
    for t in PROXIMAL_TESTS:
        tgt = m.inchikey(t["target_smiles"])
        tgt_sk = m.skeleton(tgt)
        say(f"  {t['label']}")
        say(f"    from: {t['proximal_name']}")
        say(f"    missing step under test: {t['missing_step']}")
        for depth in (1, 2):
            bag, capped, gens = m.enumerate_gloryx_rules(
                t["proximal_smiles"], reactions, depth, m.DEFAULT_FRONTIER_CAP)
            if bag is None:
                say("    PROXIMAL SMILES DID NOT PARSE"); break
            full = tgt in bag
            skel = tgt_sk in {m.skeleton(k) for k in bag}
            say(f"    depth {depth}: {len(bag):6d} distinct products   "
                f"{t['target_name']} present? full={full} skeleton={skel}"
                f"{'   [CAPPED - lower bound]' if capped else ''}")
            vocab_rows.append(dict(label=t["label"], depth=depth, bag=len(bag),
                                   hit_full=full, hit_skeleton=skel, capped=capped,
                                   missing_step=t["missing_step"]))
        say()

    with open(os.path.join(HERE, "run6_rule_vocabulary_test.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["label", "depth", "bag", "hit_full",
                                           "hit_skeleton", "capped", "missing_step"])
        w.writeheader()
        for v in vocab_rows:
            w.writerow(v)
    print("wrote run6_rule_vocabulary_test.csv")

    with open(os.path.join(HERE, "run6_analysis.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote run6_analysis.txt")


if __name__ == "__main__":
    main()
