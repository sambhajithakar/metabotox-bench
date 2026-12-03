#!/usr/bin/env python3
"""
Run 7 analysis — all five arms on the expanded gold set, reported beside the n = 18 numbers.

3 December 2026.

Conventions are those of Runs 1, 2, 4 and 5 and are not changed here:
  * the parent stays IN the candidate bag
  * matching on the full InChIKey and on the 14-character skeleton block, both reported
  * a tool error is NOT a miss: it is an exclusion, named in the output
  * all matching is recomputed by RDKit from the SMILES each tool returned; no tool's own
    identifier field is trusted

Two further exclusions are specific to Run 7 and are carried in the structure table's
`measured` column with a reason: dichloromethane -> carbon monoxide and
arsenite -> MMA(III). Both are outside what any organic metabolite enumerator represents.
The NERDD server independently agreed about the second one, refusing it with
"Molecule contains invalid elements As".

The script prints REPRODUCTION CHECKS first: the n = 18 subset of this run must reproduce
the numbers already published in Runs 1-5. If one of those lines does not match, nothing
below it should be believed, and the script says so rather than carrying on quietly.
"""
import csv
import json
import os
import sys
from math import comb

from rdkit import Chem, RDLogger
from rdkit.Chem.inchi import MolToInchiKey

RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__))

STRUCT = os.path.join(HERE, "run7_structures.csv")
ARM1 = os.path.join(HERE, "run7_arm1_sygma.csv")
ARM2 = os.path.join(HERE, "run7_arm2_gloryx_rules_d2.csv")
ARM3 = os.path.join(HERE, "run7_arm3_biotransformer_s2.csv")
ARM4 = os.path.join(HERE, "run7_arm4_raw_results.json")
ARM5 = os.path.join(HERE, "run7_arm5_raw_a.json")

# The numbers already in the paper, as recorded in run1-run5 summaries. Used only as
# reproduction targets for the n=18 subset of this run.
PUBLISHED = {
    "sygma_n18_full": (7, 18),
    "gloryx_rules_d2_n18_full": (13, 18),
    "gloryx_deployed_n17_full": (6, 17),
    "metabolex_L2_n14_full": (4, 14),
}


def keys(smi):
    m = Chem.MolFromSmiles((smi or "").strip())
    if m is None:
        return None, None
    k = MolToInchiKey(m) or ""
    return (k or None), (k.split("-")[0] if k else None)


def tri(v):
    """CSV text -> True / False / None, where None means 'not evaluable'."""
    if v in ("True", "true", True):
        return True
    if v in ("False", "false", False):
        return False
    return None


# ------------------------------------------------------------------ load rows
rows = list(csv.DictReader(open(STRUCT, newline="")))
N = len(rows)


def load_csv_arm(path, hit_full_col, hit_skel_col, bag_col, status_col=None):
    if not os.path.exists(path):
        return None
    byrow = {}
    for r in csv.DictReader(open(path, newline="")):
        byrow[(r["drug_name"], r["toxic_species_name"])] = r
    out = []
    for row in rows:
        r = byrow.get((row["drug_name"], row["toxic_species_name"]))
        if r is None:
            out.append({"hit_full": None, "hit_skel": None, "bag": None,
                        "err": "row absent from arm output"})
            continue
        hf, hs = r.get(hit_full_col), r.get(hit_skel_col)
        err = ""
        # The three harnesses spell their status and note columns differently
        # ("evaluated"/"included"; sygma_note/bt_note/note). Treat the HIT field as
        # authoritative for exclusion and accept any status value the harness wrote,
        # so an arm is never silently reported as wholly unevaluable because of a
        # column-name difference. (That bug did happen in this run's first pass.)
        bad_status = status_col and r.get(status_col) not in (
            "evaluated", "included", "", None)
        if hf in ("error", "not_implemented") or bad_status:
            note = next((v for k, v in r.items() if k.endswith("_note") and v), "")
            err = note or r.get(status_col or "", "") or hf or "error"
            out.append({"hit_full": None, "hit_skel": None, "bag": None, "err": err})
            continue
        try:
            bag = int(r.get(bag_col) or 0)
        except ValueError:
            bag = None
        out.append({"hit_full": tri(hf), "hit_skel": tri(hs), "bag": bag, "err": ""})
    return out


def load_arm4():
    if not os.path.exists(ARM4):
        return None
    recs = json.load(open(ARM4))
    bags, probs = {}, {}
    for r in recs:
        i = r.get("mol_id")
        if r.get("problems"):
            probs[i] = r["problems"]
        s = r.get("metabolite_smiles")
        if s:
            bags.setdefault(i, set()).add(s)
    out = []
    for i, row in enumerate(rows):
        if i in probs:
            out.append({"hit_full": None, "hit_skel": None, "bag": None,
                        "err": json.dumps(probs[i])[:140]})
            continue
        bag = set(bags.get(i, set())) | {row["parent_smiles"]}
        fk, sk = set(), set()
        for s in bag:
            k, s2 = keys(s)
            if k:
                fk.add(k)
                sk.add(s2)
        tk, ts = keys(row["toxic_species_smiles"])
        out.append({"hit_full": tk in fk, "hit_skel": ts in sk, "bag": len(bag), "err": ""})
    return out


def load_arm5(level=2):
    if not os.path.exists(ARM5):
        return None
    store = json.load(open(ARM5))
    out = []
    for i, row in enumerate(rows):
        e = store.get(f"{i}|{level}")
        if not e or not e.get("ok"):
            out.append({"hit_full": None, "hit_skel": None, "bag": None,
                        "err": (e or {}).get("submit_error")
                        or (e or {}).get("fetch_error") or "missing"})
            continue
        bag = {n.get("smiles") for n in e["nodes"] if n.get("smiles")} \
            | {row["parent_smiles"]}
        fk, sk = set(), set()
        for s in bag:
            k, s2 = keys(s)
            if k:
                fk.add(k)
                sk.add(s2)
        tk, ts = keys(row["toxic_species_smiles"])
        out.append({"hit_full": tk in fk, "hit_skel": ts in sk, "bag": len(bag), "err": ""})
    return out


ARMS = {}
TAGS = {}


def add(label, tag, data):
    if data:
        ARMS[label] = data
        TAGS[label] = tag


# Column prefixes differ between the three harnesses; they are the harnesses' own and
# are not renamed here, so each arm's output file stays readable against its own script.
add("SyGMa default (2 phase-1, 1 phase-2)", "sygma",
    load_csv_arm(ARM1, "sygma_hit_full", "sygma_hit_skeleton", "sygma_bag_size", "status"))
add("GLORYx rule set, exhaustive depth 2 (UPPER BOUND)", "gloryx_rules",
    load_csv_arm(ARM2, "gloryx_rules_hit_full", "gloryx_rules_hit_skeleton",
                 "gloryx_rules_bag_size", "status"))
add("BioTransformer 3.0, 2 steps (hits sound, MISSES NOT SOUND)", "biotransformer",
    load_csv_arm(ARM3, "bt_hit_full", "bt_hit_skeleton", "bt_bag_size", "status"))
add("GLORYx as deployed (public NERDD server)", "gloryx_deployed", load_arm4())
add("MetabolEx, level 2 (live service)", "metabolex", load_arm5())


# ------------------------------------------------------------------ denominators
def is_parent_driven(i):
    pk, _ = keys(rows[i]["parent_smiles"])
    tk, _ = keys(rows[i]["toxic_species_smiles"])
    return pk is not None and pk == tk


IDX_ALL = [i for i in range(N) if not is_parent_driven(i)]
IDX_MEAS = [i for i in IDX_ALL if rows[i]["measured"] == "Y"]
IDX_N18 = [i for i in IDX_MEAS if rows[i]["cohort"] == "n18"]
IDX_NEW = [i for i in IDX_MEAS if rows[i]["cohort"] == "new"]
IDX_CTRL = [i for i in range(N) if is_parent_driven(i)]


def cov(arm, idx, field="hit_full"):
    """(hits, evaluable, excluded, mean bag) over idx for one arm."""
    ev = [i for i in idx if arm[i][field] is not None]
    hits = sum(1 for i in ev if arm[i][field])
    bags = [arm[i]["bag"] for i in ev if arm[i]["bag"] is not None]
    return hits, len(ev), len(idx) - len(ev), (sum(bags) / len(bags) if bags else 0)


def pct(h, n):
    return f"{h}/{n} = {100*h/n:.1f}%" if n else f"{h}/0 = n/a"


def line(label, arm, idx, field="hit_full"):
    h, n, x, b = cov(arm, idx, field)
    s = f"    {label:<26} {pct(h, n):>18}   mean bag {b:7.1f}"
    if x:
        s += f"   [{x} excluded, not scored as misses]"
    return s


print("=" * 78)
print("RUN 7 — all arms on the expanded gold set")
print("=" * 78)
print(f"\nStructure table rows                : {N}")
print(f"Parent-driven control rows          : {len(IDX_CTRL)}  "
      f"({', '.join(rows[i]['drug_name'] for i in IDX_CTRL)})")
print(f"Transformation rows                 : {len(IDX_ALL)}")
print(f"  excluded from measured denominator: {len(IDX_ALL) - len(IDX_MEAS)}")
for i in IDX_ALL:
    if rows[i]["measured"] != "Y":
        print(f"    - {rows[i]['drug_name']} -> {rows[i]['toxic_species_name']}"
              f"  [{rows[i]['not_measured_reason']}]")
print(f"MEASURED DENOMINATOR                : {len(IDX_MEAS)}"
      f"   (n18 cohort {len(IDX_N18)} + new {len(IDX_NEW)})")
print(f"\nArms loaded: {len(ARMS)}")
for k in ARMS:
    print(f"  - {k}")

# ------------------------------------------------------------ reproduction checks
print("\n" + "=" * 78)
print("REPRODUCTION CHECKS — the n=18 subset must reproduce the published numbers")
print("=" * 78)
fails = []


def check(tag, arm_name, idx, published):
    if arm_name not in ARMS:
        print(f"  {tag:<34} ARM NOT RUN")
        return
    h, n, x, _ = cov(ARMS[arm_name], idx)
    ph, pn = published
    ok = (h, n) == (ph, pn)
    print(f"  {tag:<34} got {h}/{n}   published {ph}/{pn}   "
          f"{'MATCH' if ok else '*** MISMATCH ***'}")
    if not ok:
        fails.append(tag)


check("Run 1  SyGMa, n=18", "SyGMa default (2 phase-1, 1 phase-2)",
      IDX_N18, PUBLISHED["sygma_n18_full"])
check("Run 2  GLORYx rules d2, n=18", "GLORYx rule set, exhaustive depth 2 (UPPER BOUND)",
      IDX_N18, PUBLISHED["gloryx_rules_d2_n18_full"])

# Run 4 was reported on n=17: the n=18 cohort minus methanol, which the server refused.
if "GLORYx as deployed (public NERDD server)" in ARMS:
    dep = ARMS["GLORYx as deployed (public NERDD server)"]
    idx17 = [i for i in IDX_N18 if dep[i]["hit_full"] is not None]
    h, n, x, _ = cov(dep, idx17)
    ph, pn = PUBLISHED["gloryx_deployed_n17_full"]
    ok = (h, n) == (ph, pn)
    print(f"  {'Run 4  GLORYx deployed, n=17':<34} got {h}/{n}   published {ph}/{pn}   "
          f"{'MATCH' if ok else '*** MISMATCH ***'}")
    if not ok:
        fails.append("Run 4 deployed n=17")
    for i in IDX_N18:
        if dep[i]["hit_full"] is None:
            print(f"      server refused: {rows[i]['drug_name']} — {dep[i]['err'][:70]}")

if "MetabolEx, level 2 (live service)" in ARMS:
    mx = ARMS["MetabolEx, level 2 (live service)"]
    idx14 = [i for i in IDX_N18 if mx[i]["hit_full"] is not None]
    h, n, x, _ = cov(mx, idx14)
    ph, pn = PUBLISHED["metabolex_L2_n14_full"]
    ok = (h, n) == (ph, pn)
    print(f"  {'Run 5  MetabolEx L2, n=14':<34} got {h}/{n}   published {ph}/{pn}   "
          f"{'MATCH' if ok else '*** MISMATCH ***'}")
    if not ok:
        fails.append("Run 5 MetabolEx n=14")
    for i in IDX_N18:
        if mx[i]["hit_full"] is None:
            print(f"      not evaluable: {rows[i]['drug_name']} — {mx[i]['err'][:70]}")

if fails:
    print("\n  *** ONE OR MORE REPRODUCTION CHECKS FAILED: " + ", ".join(fails))
    print("  *** Treat every number below as unverified until this is explained.")
    print("  *** A live service may have changed since the original run; that is itself")
    print("  *** a finding and must be reported as one, not smoothed over.")
else:
    print("\n  All reproduction checks that could be run MATCHED.")

# ------------------------------------------------------------------ main result
print("\n" + "=" * 78)
print("COVERAGE — full InChIKey")
print("=" * 78)
for name, arm in ARMS.items():
    print(f"\n  {name}")
    print(line("n=18 cohort", arm, IDX_N18))
    print(line("new rows", arm, IDX_NEW))
    print(line("COMBINED (measured)", arm, IDX_MEAS))

print("\n" + "=" * 78)
print("COVERAGE — skeleton InChIKey (stereochemistry ignored)")
print("=" * 78)
for name, arm in ARMS.items():
    print(f"\n  {name}")
    print(line("n=18 cohort", arm, IDX_N18, "hit_skel"))
    print(line("new rows", arm, IDX_NEW, "hit_skel"))
    print(line("COMBINED (measured)", arm, IDX_MEAS, "hit_skel"))

# ------------------------------------------------- the two-parent / one-species pair
print("\n" + "=" * 78)
print("THE TWO-PARENT / ONE-SPECIES PAIR — 2,5-hexanedione from n-hexane and 2-hexanone")
print("=" * 78)
pair = [i for i in range(N) if rows[i]["toxic_species_name"] == "2,5-hexanedione"]
if len(pair) == 2:
    for name, arm in ARMS.items():
        bits = []
        for i in pair:
            v = arm[i]["hit_full"]
            bits.append(f"{rows[i]['drug_name'].split(' ')[0]}="
                        f"{'hit' if v else ('MISS' if v is False else 'n/e')}")
        print(f"  {name[:52]:<52} {'  '.join(bits)}")
    print("\n  Read this carefully. Where one parent hits and the other misses, the species")
    print("  IS expressible by that arm — the hit proves it — and the miss is therefore a")
    print("  statement about reach from that scaffold within the budget, NOT about the")
    print("  vocabulary. That distinction is what this pair was added to make, and it is")
    print("  the only place in the benchmark where the two can be separated directly.")
else:
    print("  pair not found in the table")

# ------------------------------------------------------------------ nesting
def mcnemar_exact(a, b):
    n = a + b
    if n == 0:
        return 1.0
    lo = min(a, b)
    return min(1.0, 2 * sum(comb(n, k) for k in range(0, lo + 1)) / 2 ** n)


def discordance(field):
    """Every pair's discordance under one matching rule. Returns the verdicts so the
    two matching rules can be compared against each other afterwards."""
    verdicts = {}
    names = list(ARMS)
    for x in range(len(names)):
        for y in range(x + 1, len(names)):
            A, B = ARMS[names[x]], ARMS[names[y]]
            idx = [i for i in IDX_MEAS
                   if A[i][field] is not None and B[i][field] is not None]
            aonly = [i for i in idx if A[i][field] and not B[i][field]]
            bonly = [i for i in idx if B[i][field] and not A[i][field]]
            p = mcnemar_exact(len(aonly), len(bonly))
            nested = (len(bonly) == 0 and len(aonly) > 0) or \
                     (len(aonly) == 0 and len(bonly) > 0)
            verdicts[(names[x], names[y])] = (len(idx), len(aonly), len(bonly),
                                              p, nested)
            print(f"\n  {names[x][:46]}\n  vs {names[y][:46]}")
            print(f"    common evaluable n = {len(idx)};  "
                  f"first-only {len(aonly)}, second-only {len(bonly)};  "
                  f"exact p = {p:.4f}{' STRICTLY NESTED' if nested else ''}")
            for i in aonly:
                print(f"      first only : {rows[i]['drug_name']} -> "
                      f"{rows[i]['toxic_species_name'][:40]}")
            for i in bonly:
                print(f"      second only: {rows[i]['drug_name']} -> "
                      f"{rows[i]['toxic_species_name'][:40]}")
    return verdicts


print("\n" + "=" * 78)
print("PAIRWISE DISCORDANCE on the measured denominator (full InChIKey)")
print("=" * 78)
V_FULL = discordance("hit_full")

print("\n" + "=" * 78)
print("PAIRWISE DISCORDANCE on the measured denominator (skeleton InChIKey)")
print("=" * 78)
V_SKEL = discordance("hit_skel")

# Does the matching rule change any verdict? At n=18 full-key and skeleton coverage were
# identical for every arm, so this question could not arise. At the larger n it can, and a
# pair whose nesting or significance depends on the matching rule must be reported as
# depending on it rather than as a result.
print("\n" + "=" * 78)
print("WHERE THE MATCHING RULE CHANGES THE VERDICT")
print("=" * 78)
flipped = []
for key, (n_f, a_f, b_f, p_f, nest_f) in V_FULL.items():
    n_s, a_s, b_s, p_s, nest_s = V_SKEL[key]
    if nest_f != nest_s or (p_f < 0.05) != (p_s < 0.05):
        flipped.append((key, (n_f, a_f, b_f, p_f, nest_f), (n_s, a_s, b_s, p_s, nest_s)))
if not flipped:
    print("\n  None: every pair's nesting and significance is the same either way.")
for key, f, s in flipped:
    print(f"\n  {key[0][:46]}\n  vs {key[1][:46]}")
    print(f"    full key : {f[1]} vs {f[2]} on n={f[0]}, p = {f[3]:.4f}"
          f"{', STRICTLY NESTED' if f[4] else ''}")
    print(f"    skeleton : {s[1]} vs {s[2]} on n={s[0]}, p = {s[3]:.4f}"
          f"{', STRICTLY NESTED' if s[4] else ''}")
    print("    -> this pair's verdict DEPENDS ON THE MATCHING RULE and must be")
    print("       reported that way, with both readings given.")

# ------------------------------------------------------------------ per-row table
out = os.path.join(HERE, "run7_results.csv")
cols = ["drug_name", "toxic_species_name", "cohort", "measured", "not_measured_reason",
        "parent_driven"]
for name in ARMS:
    tag = TAGS[name]
    cols += [f"{tag}_hit_full", f"{tag}_hit_skeleton", f"{tag}_bag", f"{tag}_exclusion"]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for i, row in enumerate(rows):
        rec = {"drug_name": row["drug_name"],
               "toxic_species_name": row["toxic_species_name"],
               "cohort": row["cohort"], "measured": row["measured"],
               "not_measured_reason": row["not_measured_reason"],
               "parent_driven": str(is_parent_driven(i))}
        for name, arm in ARMS.items():
            tag = TAGS[name]
            rec[f"{tag}_hit_full"] = arm[i]["hit_full"]
            rec[f"{tag}_hit_skeleton"] = arm[i]["hit_skel"]
            rec[f"{tag}_bag"] = arm[i]["bag"]
            rec[f"{tag}_exclusion"] = arm[i]["err"]
        w.writerow(rec)
print(f"\nwrote {out}")

if fails:
    sys.exit(2)
